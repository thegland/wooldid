
*! version 1.4 2026-11-28  wooldid
* Author: Thomas Hegland, Agency for Healthcare Research and Quality
* Contact: thomas.hegland@ahrq.hhs.gov, @thomas_hegland (twitter), thomashegland.com
* This code file is the work of the author. The code comes with no endorsement, guarantee, or warranty
* from the Agency for Healthcare Research and Quality, the Department of Health
* and Human Services, or the United States government. Any views expressed within
* the code file are also those of the author, and not necessarily that of any of
* the aforementioned governmental entities.

cap prog drop wooldid
* properties(svyr) is a DISPLAY-ROUTING declaration, not an svy-support claim: Stata's
* bootstrap/jackknife prefixes route their post-replication output through
* _prefix_display only when the command's properties intersect {svyb,svyj,svyr};
* otherwise they attempt a bare `wooldid, <diopts>' replay, which parses as a
* too-few-variables r(198) here and aborts the prefix AFTER a fully successful
* replication run. svyr is the narrowest property that fixes the routing. svy itself
* remains unsupported and fails loudly (measured: svy: wooldid -> r(101)).
prog def wooldid, eclass properties(svyr)
version 16.0
  * outermost-call wrapper. wooldid reads six internal globals: WOOLDID_REPMODE (the
  * engines' replication marker), WOOLDID_REPLATW (the latticeignoreweights resample multiplicity, set
  * beside WOOLDID_REPMODE and, like it, cleared by the worker within the run), WOOLDID_REFSKIP (the
  * replication's leave to skip the reference-pool screens, set and read once the same way; see
  * wooldid_refatom), WOOLDID_REFOKP (the observed randinf() run's verdict on that leave, read once by
  * wooldid_rirun), WOOLDID_BOOTNOCOVSUB (the bootstrap negative control) and
  * WOOLDID_REFNOSKIP (withholds the leave). Left set, all but the last can
  * change a later run's numbers or checks with nothing printed, so none may outlive the call it was
  * set for: the call the user typed clears all six when it exits, however it exits. It also
  * clears WOOLDID_LEAD, the display's lead-blank switch (wooldid_lead), which only moves a
  * blank line.
  * They are cleared at exit and not at entry, because the gates suite sets a switch just
  * before the call it diagnoses; and only by the user's own call, because the replications
  * nested inside it must still see the settings the engines give them. That call is found
  * by an in-call marker: WOOLDID_INCALL names a tempname scalar that only the outermost call
  * creates. Stata drops a tempname scalar when the program that made it ends, however it ends,
  * so a marker whose scalar is gone is stale and is ignored. The outermost call runs the rest
  * of this program as a nested call of itself, under capture inside nobreak (the pattern help
  * break documents), so the clearing runs on success, on error and on Break alike. The inner
  * call prints its own output and errors; exit passes the rc on without reprinting it.
  * The same wrapper keeps the caller's e() across a failed call: a call that fails, at any
  * stage, leaves e() as it was before the call, as a failed Stata estimation command does.
  * Without it a failure after the stage-1 fit would leave e() holding wooldid's internal
  * reghdfe or ppmlhdfe regression on tempvar regressors, and a failure after the post would
  * leave the failed call's own partial or
  * half-rewired results. The caller's e() is copied aside before the call (_estimates hold,
  * copy: the call still sees it, which update and replay need) and put back on any nonzero
  * rc, after the caller's frame is restored, since the copy's e(sample) lives in that frame's
  * data; on success the copy is dropped. restore makes Stata put it back itself if the
  * program ends before either line runs. That includes a failure in or after an engine's
  * replication loop: the engine restores this call's observed run on its way out, and the
  * caller's results then replace it. Only the user's own call holds; the replications
  * nested inside it are the engines' business and are not slowed by a copy each. If the
  * copy cannot be made (Stata's limit of 300 held results), the call runs as before
  local wdsh_top 1
  if "${WOOLDID_INCALL}" != "" {
    cap confirm scalar ${WOOLDID_INCALL}
    if _rc == 0 local wdsh_top 0
  }
  if `wdsh_top' {
    tempname wdsh_live wdsh_hold
    local wdsh_cfr `c(frame)'
    nobreak {
      scalar `wdsh_live' = 1
      global WOOLDID_INCALL `wdsh_live'
      cap _estimates hold `wdsh_hold', copy restore nullok
      local wdsh_held = (_rc == 0)
      capture noisily break wooldid `0'
      local wdsh_trc = _rc
      * on success the copy must go, or restore would put the caller's e() back over this
      * run's results when the program ends: drop it (which also removes its e(sample)
      * variable at once), and if that fails, cancel the restore the documented way
      if `wdsh_held' & `wdsh_trc' == 0 {
        cap _estimates drop `wdsh_hold'
        if _rc != 0 cap _estimates unhold `wdsh_hold', not
      }
      else if `wdsh_held' {
        if "`c(frame)'" != "`wdsh_cfr'" cap frame change `wdsh_cfr'
        cap _estimates unhold `wdsh_hold'
      }
      macro drop WOOLDID_INCALL WOOLDID_REPMODE WOOLDID_REPLATW WOOLDID_REFSKIP WOOLDID_REFOKP WOOLDID_BOOTNOCOVSUB WOOLDID_REFNOSKIP WOOLDID_LEAD
    }
    exit `wdsh_trc'
  }
  * replay: wooldid typed alone after a successful wooldid estimation redisplays the
  * stored results from e() (tables and diagnostics; plots are not redrawn, and no
  * options are accepted on replay; after Stata's bootstrap or jackknife prefix it prints the
  * prefix's own table instead, below). gated on a strictly empty command line, so every
  * other invocation - including "wooldid, update" and an option typo like "wooldid,
  * att" - falls through to the worker
  if `"`0'"' == "" & "`e(cmd)'" == "wooldid" {
    * the failed-call marker: WOOLDID_LASTRC is a session global (namespaced like
    * WOOLDID_CLEANUP) set to the failing rc in the shell's rc-gated epilogue below whenever a
    * wooldid invocation fails - at the parse stage or anywhere later - and cleared there on
    * any successful completion (a failure inside either engine's replication loop, and a
    * saveplots() file refused before it by wooldid_plotpre, leave it clear). Because the
    * outermost-call wrapper at the top puts the caller's e() back on any failure, e() after a
    * failed call is a complete earlier store, and the replay rule is that such a store replays
    * even after a failed call, as does one selected with estimates restore, and that an option
    * typed on the replay line (a normal call, which fails) does not block the next bare replay. So
    * the marker refuses only a store that fails the replay contract: the two conditions
    * wooldid_display gates on (e(wdid_replayv) and e(wdidmainresults)), checked here first so
    * the refusal names the failed call. That leaves the one case the wrapper cannot cover, a
    * failure when the caller's e() could not be set aside, to the display's own gate.
    * shell-level state only: never posted to e(), invisible to the c_local closure, and
    * this check lives strictly inside the empty-line branch, so "wooldid, update" and every
    * other non-empty call is untouched (a failed update still sets the marker, and a valid
    * store still replays after it)
    if "${WOOLDID_LASTRC}" != "" {
      cap confirm matrix e(wdidmainresults)
      if _rc != 0 | "`e(wdid_replayv)'" != "3" {
        dis as error "{p 0 4 2}Error: the last wooldid call failed; refit wooldid before replaying.{p_end}"
        exit 198
      }
    }
    * after Stata's bootstrap or jackknife prefix (bootstrap _b: wooldid ...), e() is the
    * prefix's post: e(cmd) stays wooldid, e(prefix) names the prefix, and e(V) is the prefix's
    * covariance, while the hidden e(wdid_*) state still describes the observed run's analytic
    * tables. Replaying those would print analytic standard errors under a header that does not
    * say they are not the posted ones, so the replay is handed to Stata's own prefix display,
    * exactly as regress does (regress.ado's Display) and as typing bootstrap or jackknife alone
    * does
    if "`e(prefix)'" != "" {
      _prefix_display
      exit
    }
    wooldid_display , part(1)
    wooldid_display , part(roth)
    wooldid_display , part(2)
    * no blank line between part(2) and the engine footers: the live engine branches below
    * call part(ri) and part(boot) straight after part(2) and its plots, and replay must
    * match them line for line (test_bootstrap_gates G43, test_randinf P9b)
    wooldid_display , part(ri)
    wooldid_display , part(boot)
    exit
  }
  * thin shell: run the worker under capture so that when a run fails midway, the
  * caller's frame is restored and this run's scratch estimates are removed before
  * the error is re-raised. the epilogue is rc-gated: successful runs are untouched by
  * construction. the worker registers what it actually created this run in the
  * WOOLDID_CLEANUP global (keep / fullmodel / ppml) so the epilogue never removes a
  * user-owned object the worker did not create. e() posted by the worker survives the
  * shell; rc and error messages pass through exactly (exit, not error - error reprints)
  local wdsh_ec "`c(emptycells)'"
  qui frame
  local wdsh_frame `r(currentframe)'
  cap macro drop WOOLDID_CLEANUP
  * drop a stale restore global too, so the restore below depends only on THIS call's worker
  cap macro drop WOOLDID_LEVEL0
  * arm the lead blank line of the message block (wooldid_lead) for the user's own call; a
  * replication nested in it does not arm it
  if "${WOOLDID_REPMODE}" == "" global WOOLDID_LEAD 1
  capture noisily wooldid_worker `0'
  local wdsh_rc = _rc
  nobreak {
    * the worker sets level() for the duration of the call; restore the caller's. captured, so
    * a restore that errors cannot abort a run whose worker succeeded and posted e(), skip the
    * WOOLDID_LASTRC update, or skip the epilogue's frame and scratch-estimate cleanup. wdsh_rc
    * is read above, before this block, so the capture cannot disturb it. inside nobreak, so a
    * Ctrl-C arriving between the worker and the epilogue cannot strand the session level
    if "$WOOLDID_LEVEL0" != "" {
      capture set level $WOOLDID_LEVEL0
      macro drop WOOLDID_LEVEL0
    }
    local wdsh_flags "$WOOLDID_CLEANUP"
    cap macro drop WOOLDID_CLEANUP
    * replay-staleness marker consumed by the replay branch above: any failed
    * invocation (parse-stage or later) records its rc; any successful completion
    * (estimation or update) clears it (assigning an empty value drops a global)
    if `wdsh_rc' != 0 global WOOLDID_LASTRC `wdsh_rc'
    else global WOOLDID_LASTRC
    if `wdsh_rc' != 0 {
      * set emptycells is program-scoped (stata restores it automatically at program
      * exit); this restore is belt-and-braces against version drift only
      if "`c(emptycells)'" != "`wdsh_ec'" set emptycells `wdsh_ec'
      * stata auto-drops the worker's tempname frames on error but then leaves the
      * user in the default frame, not the frame wooldid was called from
      qui frame
      if "`r(currentframe)'" != "`wdsh_frame'" cap frame change `wdsh_frame'
      if strpos("`wdsh_flags'", "keep") == 0 {
        if strpos("`wdsh_flags'", "fullmodel") != 0 cap est drop ___wooldidfullmodel
        if strpos("`wdsh_flags'", "repmodel") != 0 cap est drop ___wooldidrepmodel
        * frame-qualified: if the failure destroyed the snapshot frame, the restore above
        * cap-fails and an unqualified drop would act on whatever frame is current -
        * deleting an unrelated variable of this name there. qualified, it cap-fails
        * benignly instead
        if strpos("`wdsh_flags'", "ppml") != 0 cap frame `wdsh_frame': drop _ppmlhdfe_d
      }
    }
  }
  * maxvar diagnosis. the preflight upstream fails fast only where the variable demand is
  * certain, so a run can still reach stata's variable limit late. arriving there, the user sees only stata's
  * bare "maxvar too small", which says nothing about what in this command consumed the
  * variables. rc-gated on 907, so a successful run never evaluates it and it costs nothing
  if `wdsh_rc' == 907 dis as error "{p 0 4 2}Note: r(907) is Stata's variable limit; maxvar is currently `=c(maxvar)'.{p_end}"
  if `wdsh_rc' != 0 exit `wdsh_rc'

  * randomization inference: runs only after a fully successful estimation. the worker set
  * wdp_on and deferred its table display and plots, as it does under bootstrap();
  * re-running wooldid_validate materializes every normalized option here (the c_local
  * blanket), from which the rep command line is built. the observed results are stored,
  * the rep loop re-runs wooldid quietly on rerandomized onset assignments accumulating the
  * full rep e(b) name-aligned (wooldid_rirun), the observed results are restored,
  * every reported inference surface is rewired to the randomization distribution
  * (wooldid_riwire, wooldid_rijnt, wooldid_ricellsx), and the (e()-driven) display
  * prints the rewired tables, the deferred plots and the part(ri) footer. only
  * randomization inference p-values are shown under randinf(); equality tests
  * are randomization tests of a fixed-metric statistic; the intervals are shift intervals;
  * the observed run computes analytic standard errors unless fastnose is typed (ignored
  * under ritstat)
  if "`wdp_on'" == "1" {
    qui wooldid_validate `0'
    * saveplots(): every file the deferred plot calls below will write is checked here, before
    * the replication loop, as risave() is (wooldid_plotpre). A refusal leaves the replay
    * marker clear, as a failed loop does below; the wrapper at the top then puts the caller's
    * e() back, as after any failure
    if "`saveplots'" != "" & "`saveplotsrep'" == "" wooldid_plotpre , stem(`saveplots') cfx(`makecfxplots') es(`makeplots') ptp(`pretrendtest')
    * rep option string: keep everything that shapes the point estimates - including
    * subgroups (their rows are rerandomized too) and the cfx plot requests (their cells are
    * harvested by key); strip display/diagnostic/plot work and the randomization-inference options
    * themselves; reps run under fastnose (only coefficients are consumed) unless
    * ritstat, in which case each replication also produces a VCE so its own standard
    * errors can form its t-ratios
    local wdp_rohead `att' `att_it' `att_itime' `att_i' `esfixedbaseperiod' `timetrends' `poisson' `ccnoabsorb' `latticeignoreweights'
    if "`ritstat'" == "" local wdp_rohead `wdp_rohead' fastnose
    if "`cluster'" != "" local wdp_rohead `wdp_rohead' cluster(`cluster')
    * the two covariate payloads are emitted twice, as the bootstrap block below emits
    * its own: as typed (wdp_rocov) and with the cohort variable's name replaced by the
    * placeholder __wdprepi (wdp_rocov2), which wooldid_rirun replaces by the name of the i it
    * rebuilds in each rerandomization. When the clusters lie inside cohorts the replications
    * regroup i by the onsets they drew, and a covariate that names i - fe(i#c.t),
    * controls(c.x#i.i) - must follow that regrouping, or the reference statistics are a
    * different function of the data from the observed statistic. The second string is handed
    * over only when a term was rewritten, and wooldid_rirun reads it only when it rebuilds i:
    * on every other run the replications get the string they always got, byte for byte
    local wdp_rocov
    local wdp_rocov2
    local wdp_covsub 0
    foreach wdpo in fe controls {
      if `"``wdpo''"' == "" continue
      local wdp_rocov `wdp_rocov' `wdpo'(``wdpo'')
      wooldid_isub , ivar(`i') new(__wdprepi) payload(``wdpo'')
      local wdp_rocov2 `wdp_rocov2' `wdpo'(`r(payload)')
      local wdp_covsub = `wdp_covsub' + r(n)
    }
    local wdp_rotail
    if "`woolcontrols'" != "" & "`woolcabs'" != "" local wdp_rotail `wdp_rotail' woolcontrols(`woolcontrols', `woolcabs')
    else if "`woolcontrols'" != "" local wdp_rotail `wdp_rotail' woolcontrols(`woolcontrols')
    if "`nofastcollapse'" != "" local wdp_rotail `wdp_rotail' nofastcollapse
    if "`contreat'" != "" local wdp_rotail `wdp_rotail' contreat(`contreat') contreatpoly(`contreatpoly')
    if `"`contreatcontrols'"' != "" local wdp_rotail `wdp_rotail' contreatcontrols(`contreatcontrols')
    * lattice() and cfxlattice() naming i are emitted twice the same way: as typed (wdp_rolat)
    * and with the name replaced by the placeholder (wdp_rolat2), so a lattice that is i groups
    * the rows by the rebuilt i, as the lattice types byCohort and byCohortByTime already do
    * (they are built from the i each replication is handed). lattice() is a string option, so
    * a one-word lattice (a variable) is unabbreviated before the comparison; a lattice type and
    * its count are never rewritten
    local wdp_lati `lattice'
    if `"`lattice'"' != "" & wordcount(`"`lattice'"') == 1 {
      cap unab wdp_latu : `lattice', max(1)
      if _rc == 0 & "`wdp_latu'" == "`i'" local wdp_lati __wdprepi
    }
    local wdp_cfxi `cfxlattice'
    if "`cfxlattice'" == "`i'" local wdp_cfxi __wdprepi
    local wdp_rolat
    local wdp_rolat2
    if `"`lattice'"' != "" {
      local wdp_rolat lattice(`lattice')
      local wdp_rolat2 lattice(`wdp_lati')
      if "`wdp_lati'" == "__wdprepi" local ++wdp_covsub
    }
    if "`makecfxplots'" != "" {
      local wdp_rolat `wdp_rolat' makecfxplots
      local wdp_rolat2 `wdp_rolat2' makecfxplots
      if "`cfxlattice'" != "" {
        local wdp_rolat `wdp_rolat' cfxlattice(`cfxlattice')
        local wdp_rolat2 `wdp_rolat2' cfxlattice(`wdp_cfxi')
        if "`wdp_cfxi'" == "__wdprepi" local ++wdp_covsub
      }
      local wdp_rocfx
      if "`cfxplottypes'" != "" local wdp_rocfx `wdp_rocfx' cfxplottypes(`cfxplottypes')
      if "`makecfxplotsbysg'" != "" local wdp_rocfx `wdp_rocfx' makecfxplotsbysg
      if "`cfxplotnose'" != "" local wdp_rocfx `wdp_rocfx' cfxplotnose
      local wdp_rolat `wdp_rolat' `wdp_rocfx'
      local wdp_rolat2 `wdp_rolat2' `wdp_rocfx'
    }
    local wdp_rotailb
    if "`contreat'" != "" & "`contreatelasticity'" != "" local wdp_rotailb `wdp_rotailb' contreatelasticity
    if "`subgroups'" != "" local wdp_rotailb `wdp_rotailb' subgroups(`subgroups')
    * the RAW user esprelength (validate's esf normalization re-fires on every nested
    * re-parse) and the user's OWN safety value, as the bootstrap block emits them
    if `esprelengthraw' != 0 local wdp_rotailb `wdp_rotailb' esprelength(`esprelengthraw')
    if "`esposttrip'" == "no" local wdp_rotailb `wdp_rotailb' espostlength(-999)
    else if `espostlength' != 0 local wdp_rotailb `wdp_rotailb' espostlength(`espostlength')
    local wdp_rotailb `wdp_rotailb' esrelativeto(`esrelativeto')
    if "`safetyinput'" != "" local wdp_rotailb `wdp_rotailb' safety(`safetyinput')
    if `regtol' != 9 local wdp_rotailb `wdp_rotailb' regtol(`regtol')
    if `oostreatedcontrols' != 0 local wdp_rotailb `wdp_rotailb' oostreatedcontrols(`oostreatedcontrols')
    * assembled in the order the string always had (head, fe(), controls(), the tail with the
    * lattice options in their place)
    local wdp_ro `wdp_rohead'
    foreach wdpseg in wdp_rocov wdp_rotail wdp_rolat wdp_rotailb {
      if `"``wdpseg''"' != "" local wdp_ro `wdp_ro' ``wdpseg''
    }
    local wdp_ro2
    if `wdp_covsub' > 0 {
      local wdp_ro2 `wdp_rohead'
      foreach wdpseg in wdp_rocov2 wdp_rotail wdp_rolat2 wdp_rotailb {
        if `"``wdpseg''"' != "" local wdp_ro2 `wdp_ro2' ``wdpseg''
      }
    }
    local wdp_est `att' `att_it' `att_i' `att_itime'
    if "`wdp_est'" == "" local wdp_est att
    local wdp_ts = ("`ritstat'" != "")
    tempname wdpobs wdpdist wdpcomp wdpobsb wdpacc wdpsacc wdpcmpb wdpcmpse wdpcell wdpcell0 wdpasg wdpcasg wdpexcl wdpaseo
    matrix `wdpobsb' = e(b)
    * the observed run's estimated elements (excl = 0) and its analytic standard errors, read
    * while the observed e() is live: a replication that fails to estimate any of those
    * elements is a failed replication (wooldid_rirun)
    wooldid_riwalk , obsb(`wdpobsb') excl(`wdpexcl') aseobs(`wdpaseo')
    qui est sto `wdpobs'
    cap noi wooldid_rirun , y(`y') i(`i') t(`t') ttrevar(`ttre_asgiven') clus(`cluster') randinf(`randinf') reps(`reps') `riexact' ristrata(`ristrata') riprobs(`riprobs') `ritstat' repopts(`wdp_ro') repopts2(`wdp_ro2') estimands(`wdp_est') wtype(`wdp_wt') wexp(`wdp_wx') ifr(`wdp_if') distname(`wdpdist') compname(`wdpcomp') obsb(`wdpobsb') accname(`wdpacc') seaccname(`=cond(`wdp_ts', "`wdpsacc'", "")') cmpbname(`wdpcmpb') cmpsename(`=cond(`wdp_ts', "`wdpcmpse'", "")') cellacc(`=cond("`makecfxplots'" != "", "`wdpcell'", "")') cell0(`wdpcell0') rseed(`rseed') asgname(`=cond("`risave'" != "", "`wdpasg'", "")') cohname(`=cond("`risave'" != "", "`wdpcasg'", "")') oostreatedcontrols(`oostreatedcontrols') excl(`wdpexcl') aseobs(`wdpaseo') si(`safetyinput')
    local wdp_rc = _rc
    qui est restore `wdpobs'
    cap est drop `wdpobs'
    global WOOLDID_LASTRC
    if `wdp_rc' != 0 exit `wdp_rc'
    * the cautions of the rewiring below form a block of their own between the progress lines
    * and the header: re-arm its lead blank line (wooldid_lead)
    global WOOLDID_LEAD 1
    * from here until the display completes, e() is being rewired to the randomization
    * inference: an uncaught failure in between leaves a half-rewired e(), which the wrapper
    * at the top replaces with the caller's e(). The marker set here records the failure (it is
    * cleared at the end of this block; a plot failure records its rc the same way)
    global WOOLDID_LASTRC postloop
    * run-level randomization-inference results on the restored observed results
    ereturn local ri_method `randinf'
    if "`rseed'" != "" ereturn local ri_seed `rseed'
    ereturn local ri_rngstate `wdp_r_rng0'
    ereturn hidden local wdid_riest `wdp_est'
    ereturn scalar ri_reps = `wdp_r_reps'
    ereturn scalar ri_completed = `wdp_r_done'
    ereturn scalar ri_failed = `wdp_r_fail'
    ereturn scalar ri_npossible = `wdp_r_npd'
    ereturn local ri_npossible_str `wdp_r_nps'
    ereturn local ri_stat = cond(`wdp_ts', "t", "b")
    * posted only under a cluster() other than i. 1 = the replications regrouped i by the
    * assignment they drew (clusters inside cohorts); 0 = every level of i lies inside one
    * cluster, where nothing is rebuilt
    if "`cluster'" != "`i'" ereturn scalar ri_irebuilt = `wdp_r_rebuilt'
    local wdp_M = cond("`riexact'" != "", "`wdp_r_reps'", ".")
    * the kernels switch the share convention on membership - is the observed statistic one of
    * the reference values - rather than on completeness. 0 when there is no observed row to
    * point at
    local wdp_OR = cond("`riexact'" != "" & "`wdp_r_obsrow'" != "", "`wdp_r_obsrow'", "0")
    * rewire the coefficient tables and post the stripe-aligned surfaces (eclass sub)
    wooldid_riwire , acc(`wdpacc') obsb(`wdpobsb') cmpb(`wdpcmpb') seacc(`wdpsacc') cmpse(`wdpcmpse') level(`level') m(`wdp_M') orow(`wdp_OR') done(`wdp_r_done') excl(`wdpexcl') aseobs(`wdpaseo') ts(`wdp_ts') fn(`fastnose') gt(`iteffects') absp(`riabs') side(`riside')
    * the legacy per-estimand scalars, read from the posted kernel by name so they are
    * the SAME numbers the tables carry (one convention: equal-tailed p, 5th-95th null
    * band, randomization-distribution SD; on the t-ratio scale under ritstat)
    tempname wdpk
    matrix `wdpk' = e(ri_kernel)
    foreach wdpe in `wdp_est' {
      local wdpc = colnumb(`wdpk', "main_`wdpe'")
      if `wdpc' < . {
        ereturn scalar ri_p_`wdpe' = `wdpk'[3, `wdpc']
        * rows 11-12 are the signed level() quantiles of the null distribution - the region the
        * statistic occupies under the null - not an interval for the estimand, which is why the
        * band-specific names are the canonical pair. e(ri_ci) and every e(boot_ci_*) use
        * ll/ul for a genuine interval
        ereturn scalar ri_bandlo_`wdpe' = `wdpk'[11, `wdpc']
        ereturn scalar ri_bandhi_`wdpe' = `wdpk'[12, `wdpc']
        ereturn scalar ri_sd_`wdpe' = `wdpk'[6, `wdpc']
      }
    }
    * e(ridist) is not the twin of e(bootdist): it holds one column per requested estimand
    * on the e(ri_stat) scale (the t-ratio under ritstat), where e(bootdist) is the full
    * coefficient-draw matrix stripe-aligned to e(b). the coefficient-draw twin is
    * e(ridist_b), posted by wooldid_riwire
    * the c(max_matdim) here, the one in wooldid_riwire's `done' test, and the one in the
    * caution at the end of this block are the SAME cap written three times: Stata's limit on
    * the rows of a matrix. Keep them in step: if they drift, the run either announces a loss
    * that did not happen or loses the matrices silently
    if `wdp_r_done' <= c(max_matdim) cap ereturn matrix ridist = `wdpdist'
    * the estimand comparators on the e(ri_stat) scale (the full vector is
    * e(ri_comparator_b))
    cap ereturn matrix ri_comparator = `wdpcomp'
    * subgroup equality tests and contrasts (eclass sub)
    wooldid_rijnt , acc(`wdpacc') obsb(`wdpobsb') cmpb(`wdpcmpb') excl(`wdpexcl') aseobs(`wdpaseo') level(`level') m(`wdp_M') orow(`wdp_OR') ts(`wdp_ts') absp(`riabs') side(`riside')
    * the continuous-treatment plot cells (eclass sub)
    if "`makecfxplots'" != "" & `wdp_ncfx' > 0 {
      local wdp_cfxnames
      forval wdk = 1/`wdp_ncfx' {
        local wdp_cfxnames `wdp_cfxnames' `wdb_cfxname`wdk''
      }
      wooldid_ricellsx , cell(`wdpcell') cell0(`wdpcell0') ncfx(`wdp_ncfx') done(`wdp_r_done') names(`wdp_cfxnames') level(`level') m(`wdp_M') orow(`wdp_OR') ts(`wdp_ts') absp(`riabs') side(`riside')
    }
    * risave(): the replication draws as a .dta in the working directory. Written here,
    * before the deferred display and plots, so a plot that fails below cannot lose the file.
    * The saver prints nothing: it hands back its line (wdp_save_l1), which is printed
    * below the tables, after part(ri). A failed write is a caution, not a refusal, so the
    * run continues and the rc is posted instead: it is the only signal a quietly-run script
    * has, since the caution is suppressed by quietly while a nonzero rc never was. Posted
    * only on failure, so its presence is the flag
    if "`risave'" != "" wooldid_risave , file(`risave') acc(`wdpacc') obsb(`wdpobsb') seacc(`=cond(`wdp_ts', "`wdpsacc'", "")') aseobs(`=cond(`wdp_ts', "e(ri_ase_obs)", "")') asg(`wdpasg') clusvals(`wdp_clusvals') obsons(`wdp_obsons') cohasg(`=cond("`wdp_r_coh'" == "1", "`wdpcasg'", "")') obscoh(`wdp_obscoh') seed(`rseed') rng(`wdp_r_rng0') `risaverep'
    if "`wdp_save_rc'" != "" & "`wdp_save_rc'" != "0" ereturn local ri_save_rc `wdp_save_rc'
    * deferred display: the worker skipped these under randinf(); they read only e(),
    * which now carries the randomization inference (identical formatting, free replay)
    wooldid_display , part(1)
    if "`makecfxplots'" != "" {
      local wdcfopts
      if "`saveplots'" != "" local wdcfopts saveplots(`saveplots')
      cap noi wooldid_cfxplots , `wdcfopts' `saveplotsrep'
      local wdsh_prc = _rc
      if `wdsh_prc' != 0 {
        qui frame
        if "`r(currentframe)'" != "`wdsh_frame'" cap frame change `wdsh_frame'
        global WOOLDID_LASTRC `wdsh_prc'
        exit `wdsh_prc'
      }
    }
    wooldid_display , part(2)
    * event-study plots, deferred from the worker so they read the rewired tables: their
    * bands are the randomization-inference shift intervals the table prints. A plot failure is an
    * error of this call (its rc propagates, the caller's frame is restored and the
    * replay marker is set), as it is on a plain run. A file that already exists without
    * replace was refused before the loop (wooldid_plotpre, at the top of this block), so
    * what fails here is a write that fails for another reason.
    * The worker draws the event-study plot only when horizons exist (esprelength /
    * espostlength > 0 after the panel clips them), and this deferred call must apply the
    * same guard, else wooldid_esplots runs on an empty frame, dies r(2000) and loses the
    * whole run. The horizons are visible here as ES_ columns of the rewired e(b)
    if "`makeplots'" == "makeplots" & strpos("`: colfullnames e(b)'", "ES_") > 0 {
      local wdesopts
      if "`saveplots'" != "" local wdesopts saveplots(`saveplots')
      cap noi wooldid_esplots , `wdesopts' `saveplotsrep' `noplotnote'
      local wdsh_prc = _rc
      if `wdsh_prc' != 0 {
        qui frame
        if "`r(currentframe)'" != "`wdsh_frame'" cap frame change `wdsh_frame'
        global WOOLDID_LASTRC `wdsh_prc'
        exit `wdsh_prc'
      }
    }
    wooldid_display , part(ri)
    * the line risave() handed back above - its write-failure caution or its success line -
    * prints here, below the tables, with the run's other end-of-run cautions rather than
    * scrolling off above the display
    if "`risave'" != "" {
      dis as text `"{p 0 4 2}`wdp_save_l1'{p_end}"'
      dis as result " "
    }
    * the draw matrices are posted only up to c(max_matdim) completed replications, Stata's
    * limit on the rows of a matrix; above it this caution says so. Keyed on the same
    * `wdp_r_done' the two posting sites test, so the caution and the omission cannot disagree.
    * The replication accumulators are matrices of one row per requested replication, so a
    * request above the limit fails at their allocation and this caution cannot print today
    if `wdp_r_done' > c(max_matdim) dis as text "{p 0 4 2}Caution: could not return e(ridist), e(ridist_b) and e(ridist_se) due to Stata's `=strtrim(strofreal(c(max_matdim), "%12.0fc"))' row limit on matrices. Use risave() to save the rerandomization results to files on disk.{p_end}"
    if `wdp_r_done' > c(max_matdim) dis as result " "
    global WOOLDID_LASTRC
  }

  * bootstrap-SE orchestration - runs only after a fully successful estimation.
  * the worker set wdb_on and deferred its table display; the rep loop lives in
  * wooldid_bootrun and the e() rewiring in wooldid_bootwire (compiled-size reasons).
  * the observed results are stored, the rep loop runs nested fastnose wooldid calls
  * under reweighted [aw/pw], the observed results are restored, the reported
  * inference surfaces are rewired to the bootstrap covariance, and the (e()-driven)
  * display prints the rewired tables plus part(boot)
  if "`wdb_on'" == "1" {
    qui wooldid_validate `0'
    * saveplots(): the deferred plot files are checked before the loop, as bootsave() is; see
    * the randomization-inference block above
    if "`saveplots'" != "" & "`saveplotsrep'" == "" wooldid_plotpre , stem(`saveplots') cfx(`makecfxplots') es(`makeplots') ptp(`pretrendtest')
    * rep option string: keep everything that shapes point estimates - INCLUDING
    * subgroups (their estimands get bootstrapped) and contreatwithin (
    * omitting it silently runs the non-within model in reps because validate's
    * internal rewrite emits safety(off)); strip display/plot/diagnostic work and the
    * bootstrap options themselves. reps run under fastnose (only e(b) is consumed)
    local wdb_rohead `att' `att_it' `att_itime' `att_i' `esfixedbaseperiod' `timetrends' `poisson' `ccnoabsorb' `latticeignoreweights' `contreatwithin'
    local wdb_rohead `wdb_rohead' fastnose
    if "`cluster'" != "" local wdb_rohead `wdb_rohead' cluster(`cluster')
    * the three covariate payloads are emitted twice: as given (wdb_rocov) and with the cohort
    * variable's name replaced by __wdbnewi (wdb_rocov2), the fresh unit code the physical
    * re-id leg in wooldid_bootrun mints for each drawn copy of a cluster. Under nesting the
    * leg hands the second string to the replication, so a covariate keyed to unit identity -
    * fe(i.unit), fe(unit#c.t), controls(c.x#i.unit) - separates the copies the way the cell
    * dummies already do. The copies are exact duplicates, so the two strings give the same
    * fit up to the solver's tolerance. Only the name itself is rewritten, on token boundaries (unitx and myunit are
    * left alone); a variable that encodes i under another name, or was merged in on i,
    * cannot be found and keeps its codes across the copies, which the help says. The
    * emission order below is the order the string always had. woolcontrols() carries its
    * suboption after the rewritten varlist; its i-by-control terms are keyed on the
    * replication's own i, which on the re-id leg is the fresh unit code itself
    local wdb_rocov
    local wdb_rocov2
    local wdb_covsub 0
    foreach wdbo in fe controls woolcontrols {
      if `"``wdbo''"' == "" continue
      local wdbsub
      if "`wdbo'" == "woolcontrols" & "`woolcabs'" != "" local wdbsub , `woolcabs'
      local wdb_rocov `wdb_rocov' `wdbo'(``wdbo''`wdbsub')
      wooldid_isub , ivar(`i') new(__wdbnewi) payload(``wdbo'')
      local wdb_rocov2 `wdb_rocov2' `wdbo'(`r(payload)'`wdbsub')
      local wdb_covsub = `wdb_covsub' + r(n)
    }
    local wdb_rotail
    if "`nofastcollapse'" != "" local wdb_rotail `wdb_rotail' nofastcollapse
    if "`contreat'" != "" local wdb_rotail `wdb_rotail' contreat(`contreat') contreatpoly(`contreatpoly')
    if `"`contreatcontrols'"' != "" local wdb_rotail `wdb_rotail' contreatcontrols(`contreatcontrols')
    if `"`lattice'"' != "" local wdb_rotail `wdb_rotail' lattice(`lattice')
    * cell-level surfaces are bootstrapped rather than blanked: the replications compute
    * them too, and the loop harvests them by cell key
    if "`iteffects'" != "" local wdb_rotail `wdb_rotail' iteffects
    if "`makecfxplots'" != "" {
      local wdb_rotail `wdb_rotail' makecfxplots
      if "`cfxlattice'" != "" local wdb_rotail `wdb_rotail' cfxlattice(`cfxlattice')
      if "`cfxplottypes'" != "" local wdb_rotail `wdb_rotail' cfxplottypes(`cfxplottypes')
      if "`makecfxplotsbysg'" != "" local wdb_rotail `wdb_rotail' makecfxplotsbysg
      if "`cfxplotnose'" != "" local wdb_rotail `wdb_rotail' cfxplotnose
    }
    if "`contreat'" != "" & "`contreatelasticity'" != "" local wdb_rotail `wdb_rotail' contreatelasticity
    if "`subgroups'" != "" local wdb_rotail `wdb_rotail' subgroups(`subgroups')
    * emit the RAW user esprelength - validate's esf normalization re-fires on
    * every nested re-parse, so embedding the mutated value widens the window per rep
    if `esprelengthraw' != 0 local wdb_rotail `wdb_rotail' esprelength(`esprelengthraw')
    if "`esposttrip'" == "no" local wdb_rotail `wdb_rotail' espostlength(-999)
    else if `espostlength' != 0 local wdb_rotail `wdb_rotail' espostlength(`espostlength')
    local wdb_rotail `wdb_rotail' esrelativeto(`esrelativeto')
    * emit the user's OWN safety value (the post-validate working copy may have been
    * rewritten to off by contreatwithin; the rep re-applies the same rewrite itself)
    if "`safetyinput'" != "" local wdb_rotail `wdb_rotail' safety(`safetyinput')
    if `regtol' != 9 local wdb_rotail `wdb_rotail' regtol(`regtol')
    if `oostreatedcontrols' != 0 local wdb_rotail `wdb_rotail' oostreatedcontrols(`oostreatedcontrols')
    local wdb_ro `wdb_rohead' `wdb_rocov' `wdb_rotail'
    local wdb_ro2 `wdb_rohead' `wdb_rocov2' `wdb_rotail'
    tempname wdbobs wdbobsb wdbacc
    tempname wdbcell
    * the required set of the replicate rule, read off the observed fit. A replication counts only
    * if it estimates every coefficient the observed run estimated;
    * any other replication fails whole. An estimate the
    * observed run could not produce is not required and is left out of inference. The walk is
    * wooldid_bootwire's positional walk, whose count that program checks against e(b) after
    * the loop
    tempname wdbq
    mata: wooldid_bootqmask("`wdbq'")
    qui est sto `wdbobs'
    matrix `wdbobsb' = e(b)
    * the physical re-id leg is taken for the cell-weighted estimands: their bootstrap is
    * only correct when a twice-drawn cluster contributes its cells twice
    local wdb_reid = cond("`bootstrap'" == "standard" & "`att_it'`att_i'`att_itime'" != "", "reid", "")
    tempname wdbW wdbjk
    cap noi wooldid_bootrun , ct(`=cond(`"`contreatcontrols'"' != "" & `"`contreatcontrols'"' != "untreatedZero", "`contreat'", "")') wmat(`=cond("`bootsave'" != "", "`wdbW'", "")') jkacc(`=cond("`bootcitype'" == "bca", "`wdbjk'", "")') y(`y') i(`i') t(`t') ttrevar(`ttre_asgiven') mode(`bootstrap') `wdb_reid' reps(`reps') rseed(`rseed') clus(`cluster') repopts(`wdb_ro') repopts2(`wdb_ro2') wtype(`wdp_wt') wexp(`wdp_wx') ifr(`wdp_if') pois(`poisson') obsb(`wdbobsb') accname(`wdbacc') qmask(`wdbq') si(`safetyinput') cellacc(`=cond("`iteffects'`makecfxplots'" != "", "`wdbcell'", "")')
    local wdb_rc = _rc
    qui est restore `wdbobs'
    cap est drop `wdbobs'
    global WOOLDID_LASTRC
    if `wdb_rc' != 0 exit `wdb_rc'
    * as in the randomization-inference block: re-arm the lead blank line (wooldid_lead)
    global WOOLDID_LEAD 1
    * post-loop rewiring marker (see the randomization-inference block): cleared at the end of this block
    global WOOLDID_LASTRC postloop
    * The re-id leg duplicates clusters. A covariate that names the i variable is re-keyed to
    * the fresh unit code in each replication (wdb_ro2 above).
    * bootdf() default, resolved here because it needs the resampling-cluster count that
    * wooldid_bootrun has just returned: standard normal when the run is unclustered, and
    * t with G-1 degrees of freedom when it is clustered, G being the number of resampling
    * clusters. the bootstrap standard error is estimated rather than known, and where a
    * cluster count exists it is the natural denominator for that correction; with no
    * cluster() the resampling unit is the observation, so a G-1 rule would be N-1 and
    * indistinguishable from the normal. an explicit bootdf() always wins, and is validated
    * in wooldid_bootctl; both branches here are valid by construction
    if "`bootdf'" == "" local bootdf = cond("`cluster'" != "", "clusters", "normal")
    * the subgroup contrasts and equality tests over a structural-zero dose level or a withheld
    * pre-treatment dose row, listed from the observed tables before they are rewired
    * (wooldid_sgzero); wooldid_bootjnt leaves them without bootstrap inference
    wooldid_sgzero , list
    * rewire the posted inference surfaces to the bootstrap covariance (eclass sub)
    wooldid_bootwire , mode(`bootstrap') reps(`reps') level(`level') clus(`cluster') acc(`wdbacc') obsb(`wdbobsb') done(`wdb_r_done') fail(`wdb_r_fail') rseed(`rseed') bootdf(`bootdf') bdisp(`bootcitype') nclus(`wdb_r_nclus') jkacc(`=cond("`bootcitype'" == "bca", "`wdbjk'", "")') sb(`simultaneousbands')
    * say which of the two unit rules the run actually took. e(boot_reid) is 1 when drawn
    * copies of a cluster got fresh unit codes (every `i' lies inside one cluster() value) and
    * 0 when every unit kept its own, so a user, a test or a later reader can reconstruct
    * which variance was computed. Posted here rather than inside wooldid_bootwire: that
    * program has no `reid' local, while the shell has the regime and the covariate count in
    * scope. Safe after the rewiring because bootwire and bootjnt both `ereturn repost', which
    * preserves existing e() entries, rather than reposting the whole vector
    if "`wdb_reid'" != "" & "`cluster'" != "" {
      ereturn scalar boot_reid = `wdb_nest'
      * how many covariate terms the replications ran with the fresh unit code in place of
      * i; posted only when that rewrite was live, so an unaffected run's e() is unchanged
      if `wdb_nest' & `wdb_covsub' > 0 & "${WOOLDID_BOOTNOCOVSUB}" == "" ereturn scalar boot_covsub = `wdb_covsub'
    }
    * bootstrapped subgroup equality tests, subgroup contrasts and CI flavors (eclass sub)
    wooldid_bootjnt , level(`level') acc(`wdbacc') obsb(`wdbobsb') bootdf(`bootdf') bdisp(`bootcitype') nclus(`wdb_r_nclus') jkacc(`=cond("`bootcitype'" == "bca", "`wdbjk'", "")') zrows(`wdzrows') zfam(`wdzfam')
    * bootsave(): the replication draws as a .dta in the working directory. One row per
    * replication (_rep = 1..reps; a failed replication keeps its row, all missing) plus a
    * _rep = 0 row carrying the observed estimates, so the file can recentre its own draws.
    * Read from the
    * accumulators, not e(bootdist), so the row cap on the posted matrix does not apply.
    * Written here, before the deferred display, the pre-trend power diagnostic and the plots,
    * so a failure in any of them below cannot lose the file. The saver prints nothing: it
    * hands back its line (wdb_save_l1), which is printed below the tables, after part(boot).
    * The rc of a failed write is posted because the caution is invisible under quietly
    if "`bootsave'" != "" wooldid_bootsave , file(`bootsave') acc(`wdbacc') obsb(`wdbobsb') wmat(`=cond("`cluster'" != "", "`wdbW'", "")') wobs(`=cond("`bootstrap'" == "bayes", 1/max(`wdb_r_nclus', 1), 1)') seed(`rseed') rng(`wdb_r_rng0') `bootsaverep'
    if "`wdb_save_rc'" != "" & "`wdb_save_rc'" != "0" ereturn local boot_save_rc `wdb_save_rc'
    ereturn local boot_rngstate `wdb_r_rng0'
    * cell-level surfaces rewired to the bootstrap: e(iteffects) columns se/p/lb/ub and each
    * e(cfx*) matrix's se/t/pvalue/ll/ul, per bootcitype(). Run before the display, whose
    * part(1) prints e(iteffects)
    if "`iteffects'`makecfxplots'" != "" {
      * the cfx accumulators are numbered by wooldid_bootrun's existence count and named
      * in its c_locals; pass the names explicitly (as the randinf block does) rather than
      * re-deriving them from e(wdid_cfxmats) by position
      local wdb_cfxnames
      forval wdk = 1/`wdb_ncfx' {
        local wdb_cfxnames `wdb_cfxnames' `wdb_cfxname`wdk''
      }
      wooldid_bootcellsx , cell(`wdbcell') ncfx(`wdb_ncfx') names(`wdb_cfxnames') bdisp(`bootcitype') level(`level') bootdf(`bootdf') nclus(`wdb_r_nclus') done(`wdb_r_done')
    }
    * deferred display: worker skipped these under bootstrap; they read only e(),
    * which now carries the bootstrap inference (identical formatting, free replay)
    wooldid_display , part(1)
    * Roth pre-trend power on the bootstrap covariance: e(V_es_*) has just been replaced
    * with the bootstrap version, so running the diagnostic here feeds Roth's own formula
    * a bootstrap covariance rather than an analytic one. the two hbar scalars were
    * computed at worker level (they need tempvars that exist only inside the worker) and are handed
    * back in, written in %21x, which real() reads back bit for bit: string()'s default %9.0g keeps
    * seven significant digits, which would put e(roth_hbar_*) about 1e-7 relative off the
    * analytic run's. placed between part(1) and part(2) to match the
    * ordering the non-bootstrap path uses
    if "`pretrendtest'" != "" {
      cap noi wooldid_ptp , levels(`pretrendtest') esrel(`esrelativeto') dfr(`=cond(e(df_r) < ., string(e(df_r)), ".")') hba(`=cond(e(wdid_ptphbar_att) < ., string(e(wdid_ptphbar_att), "%21x"), ".")') hbi(`=cond(e(wdid_ptphbar_it) < ., string(e(wdid_ptphbar_it), "%21x"), ".")') level(`=cond(`level' == 0, c(level), `level')')
      local wdsh_prc = _rc
      if `wdsh_prc' != 0 {
        qui frame
        if "`r(currentframe)'" != "`wdsh_frame'" cap frame change `wdsh_frame'
        global WOOLDID_LASTRC `wdsh_prc'
        exit `wdsh_prc'
      }
    }
    * continuous-treatment plots, deferred like the event-study plots: the worker draws and
    * saves nothing under bootstrap(), so they are drawn here from the rewired e(cfx*)
    * matrices and their bands are the displayed bootstrap family's
    if "`makecfxplots'" != "" {
      local wdcfopts
      if "`saveplots'" != "" local wdcfopts saveplots(`saveplots')
      cap noi wooldid_cfxplots , `wdcfopts' `saveplotsrep'
      local wdsh_prc = _rc
      if `wdsh_prc' != 0 {
        qui frame
        if "`r(currentframe)'" != "`wdsh_frame'" cap frame change `wdsh_frame'
        global WOOLDID_LASTRC `wdsh_prc'
        exit `wdsh_prc'
      }
    }
    wooldid_display , part(2)
    * event-study plots, deferred from the worker so they read the rewired tables. the
    * bands are therefore whichever family bootcitype() selected - percentile, BC, BCa or wald
    * - and match the printed table exactly. a plot failure is an error of this call (a file
    * that already exists without replace was refused before the loop, by wooldid_plotpre).
    * the ES_ guard mirrors the worker's: the plot is drawn only when horizons exist
    * (esprelength/espostlength > 0 after the panel clips them), else wooldid_esplots runs
    * on an empty frame, dies r(2000) and loses the whole run. the horizons are visible
    * here as ES_ columns of the (rewired) e(b)
    if "`makeplots'" == "makeplots" & strpos("`: colfullnames e(b)'", "ES_") > 0 {
      local wdesopts
      if "`saveplots'" != "" local wdesopts saveplots(`saveplots')
      cap noi wooldid_esplots , `wdesopts' `saveplotsrep' `noplotnote'
      local wdsh_prc = _rc
      if `wdsh_prc' != 0 {
        qui frame
        if "`r(currentframe)'" != "`wdsh_frame'" cap frame change `wdsh_frame'
        global WOOLDID_LASTRC `wdsh_prc'
        exit `wdsh_prc'
      }
    }
    wooldid_display , part(boot)
    * the line bootsave() handed back above - its write-failure caution or its success line -
    * prints here, below the tables, with the run's other end-of-run cautions rather than
    * scrolling off above the display
    if "`bootsave'" != "" {
      dis as text `"{p 0 4 2}`wdb_save_l1'{p_end}"'
      dis as result " "
    }
    * wooldid_bootwire posts e(bootdist) only up to c(max_matdim) completed
    * replications, Stata's limit on the rows of a matrix (its `done' is `wdb_r_done' here);
    * above that this caution says so, below the tables as the randomization-inference block's twin does.
    * The c(max_matdim) in this test and the one in the `done' test of wooldid_bootwire
    * are the same cap written twice, and test/check_validate_sync.py pins
    * them to one value. As in the randomization-inference block, a reps() above the limit fails at the
    * accumulators' allocation, so this caution cannot print today
    if `wdb_r_done' > c(max_matdim) dis as text "{p 0 4 2}Caution: could not return e(bootdist) due to Stata's `=strtrim(strofreal(c(max_matdim), "%12.0fc"))' row limit on matrices. Use bootsave() to save the bootstrap replicate results to disk.{p_end}"
    * the histogram outputs are the one surface not rewired to the bootstrap: the iteffects
    * cells and the cfx matrices go through wooldid_bootcellsx, and event-study plots are drawn
    * after the rewiring. No caution is printed about it, here or in the randomization-inference block,
    * because none is needed: wooldid_hist passes nose on every one of its margins calls and
    * draws a plain frequency histogram of the per-cohort point estimates. No covariance of
    * any kind reaches them, so there is no stale interval for a reader to go looking for,
    * and neither engine changes the observed point estimates.
    if `wdb_r_done' > c(max_matdim) dis as result " "
    global WOOLDID_LASTRC
  }
  * analytic makecfxplots run: a dose plot with at least two lattice levels estimated and others
  * omitted is drawn here from its posted matrix, as the engine branches draw every plot, because
  * the worker's marginsplot would draw each omitted level as a point at 0 (wooldid_cfxone
  * keeps it from drawing them; wooldid_cfxfig decides which). the same call drops a graph left
  * in memory by an earlier run under the name of a plot that gets no figure (one lattice
  * level, or fewer than two estimated dose levels). runs only when THIS call's worker
  * posted analytic cfx matrices (wdsh_cfxan, by c_local), not on e(), which outlives a worker
  * exit that posts nothing (update). a failure is an error of this call, as a refused graph
  * save in the worker is, with the caller's frame restored as the engine branches restore it.
  * an existing file under saveplots() without replace is refused earlier, inside the worker
  * (wooldid_cfxone's gph()), before any table prints
  if "`wdsh_cfxan'" != "" {
    cap noi wooldid_cfxplots , `=cond("`e(wdid_cfxsave)'" != "", "saveplots(`e(wdid_cfxsave)')", "")' mixed `e(wdid_cfxrepl)'
    local wdsh_prc = _rc
    if `wdsh_prc' != 0 {
      qui frame
      if "`r(currentframe)'" != "`wdsh_frame'" cap frame change `wdsh_frame'
      global WOOLDID_LASTRC `wdsh_prc'
      exit `wdsh_prc'
    }
  }
  * the analytic twin of the engine branches' own wooldid_cfxplots call. runs only when THIS
  * call's worker posted analytic cfx matrices (wdsh_cfxan) with a saveplots() stem, so neither
  * engine reaches this and a run that asked for no plot data is untouched. gated on the local
  * and not on e(wdid_cfxsave) alone, which outlives a worker exit that posts nothing (update)
  * and would fire this on a stale stem. cap,
  * but not silent: a failure to write the data file must not lose an estimation that has
  * already succeeded and printed - which is not true of the engine branches, where the same
  * call also draws the figures, nor of the mixed-plot call above, which draws one - and
  * equally must not be swallowed, since no accepted option
  * may be a silent no-op and a saveplots() that quietly produced the .gph files and not the
  * .dta would be exactly that
  if "`wdsh_cfxan'" != "" & "`e(wdid_cfxsave)'" != "" {
    cap noi wooldid_cfxplots , saveplots(`e(wdid_cfxsave)') dataonly `e(wdid_cfxrepl)'
    local wdsh_dc = _rc
    * a refused save dies inside wooldid_cfxplots's tempname frame, which stata auto-drops,
    * leaving the session in default rather than the caller's frame (as after a worker
    * failure, above). restored before the caution prints, as the engine branches restore
    if `wdsh_dc' != 0 {
      qui frame
      if "`r(currentframe)'" != "`wdsh_frame'" cap frame change `wdsh_frame'
    }
    if `wdsh_dc' != 0 dis as text "{p 0 4 2}Caution: the continuous-treatment plot-data file `e(wdid_cfxsave)'_cfx.dta could not be written (r(`wdsh_dc')).{p_end}"
    * the caution ends the run with a blank line of its own, as every end-of-run line does
    if `wdsh_dc' != 0 dis as result " "
    * the rc is posted as bootsave() and risave() post theirs (e(boot_save_rc), e(ri_save_rc)):
    * the caution is invisible under quietly, while a posted rc is not. Hidden like the rest of
    * the e(wdid_*) family, and posted only on failure, so its presence is the flag
    if `wdsh_dc' != 0 ereturn hidden local wdid_cfxsave_rc `wdsh_dc'
  }
end

cap prog drop wooldid_worker
prog def wooldid_worker, eclass
version 16.0
  * internal replication marker, set by wooldid_rirun/wooldid_bootrun around each
  * nested call (inside nobreak, so it is always cleared), read here and by wooldid_validate,
  * and cleared right after that call returns. Replication results are read for their
  * coefficients alone, so blocks that only fill diagnostic e() returns can be skipped there.
  * Clearing it within the run means even a leaked marker - which the setters' nobreak
  * discipline already prevents - affects at most one run, and the outermost call's wrapper
  * at the top of the shell clears it again when that call ends.
  local wdrepmode "${WOOLDID_REPMODE}"
  * the same discipline for the replicate's multiplicity variable, which wooldid_bootrun sets
  * beside the marker on its count and bayes legs only; read by the lattice block below
  local wdreplw "${WOOLDID_REPLATW}"
  global WOOLDID_REPLATW
  * and for the leave to skip the reference-pool screens (wooldid_refatom)
  local wdrefskip "${WOOLDID_REFSKIP}"
  global WOOLDID_REFSKIP
  * the stored full model. Replications (nested wooldid calls under bootstrap() or
  * randinf()) store theirs under a separate name and always drop it at exit, so they
  * never overwrite - or, at their exit, delete - the observed run's ___wooldidfullmodel
  * that verbose retains for the user
  local wdfm ___wooldidfullmodel
  if "`wdrepmode'" != "" local wdfm ___wooldidrepmodel
  * Every Stata replication prefix (bootstrap/jackknife/simulate/permute) runs its
  * replication loop under `set coeftabresults off', which silently removes margins
  * r(table) - and this worker harvests r(table) at 16+ sites, dying r(503)
  * "conformability error" on every replicate. The setting is program-scoped, so this
  * line is automatically undone at worker exit and is a no-op in a default session.
  set coeftabresults on

* this line must remain BYTE-IDENTICAL to the syntax line in wooldid_validate
* nofastcollapse takes no abbreviation: Stata reads nofast as the off form of fast (fastnose),
* so a shortened nofast... could not be told from it. NOPLOTNOTE is written in capitals for the
* same reason: so declared, its local is noplotnote and only the full name is accepted
syntax [varlist(numeric default=none)] [if/] [aw fw pw / ] , [att att_it att_itime att_i CLUSter(varlist numeric) IMPvalues fe(varlist fv) CONTROLs(varlist fv) WOOLControls(string) TIMETRENDs SUBgroups(varname numeric) ESPRElength(integer 0) ESPOSTlength(integer 0) SAVEplots(string) POISson OOStreatedcontrols(integer 0) ESFixedbaseperiod ESRelativeto(integer -1) safety(string) MAKEPlots NOPLOTNOTE MAKECfxplots SUMmarystats HISTogramcohorteffects regtol(integer 9) contreat(varname numeric) CONTREATPoly(int 1) lattice(string) LATTICEIGnoreweights CCNOabsorb CONTREATControls(string) VERbose CFXPLOTTypes(string) cfxlattice(varname) makecfxplotsbysg cfxplotnose CONTREATELASticity CONTREATWithin update PRETRENDtest(numlist) FASTnose NOFASTCOLLAPSE iteffects randinf(string) RIEXact RITstat RISTRata(varname numeric) riprobs(string asis) risave(string) riabs riside(string) SIMULTaneousbands BOOTstrap(string) reps(integer -1) level(real 0) rseed(string) bootdf(string) BOOTCItype(string) bootsave(string)]

* Execute update before running main program
  if "`update'" == "update" {
    net install wooldid, from(https://raw.githubusercontent.com/thegland/wooldid/main/wooldidinstall/) replace
    dis as text "{p 0 4 2}Update complete; please restart stata or use 'discard' command to load the updated version of wooldid. Other dependencies (reghdfe, ftools, gtools, ppmlhdfe (optional)) must be updated manually if necessary.{p_end}"
    exit
  }

  * all parse-time validation and option normalization lives in wooldid_validate, which
  * re-parses `0' with a byte-identical copy of the syntax line above (guarded by
  * test/check_validate_sync.py) and returns its option/derived locals via c_local.
  wooldid_validate `0'
  global WOOLDID_REPMODE
  * level() applies to the analytic tables too. Every analytic interval comes from margins'
  * r(table) rows at c(level), so the level is set for the duration of this call and the
  * shell restores the caller's value on every exit path (WOOLDID_LEVEL0).
  * Replications run at the caller's level: the shell restores c(level) before the
  * randinf()/bootstrap() rep loop runs. That is harmless, since a rep is harvested for b
  * and se only and the interval machinery is handed level() explicitly.
  * The stored value is rendered with %9.0g for the same reason the level itself is (see the
  * canonicalization in validate): `= c(level)' renders the double at 16 significant digits,
  * which is exactly the text `set level' refuses, so an unrendered form could store a value
  * the shell could not give back. The guard compares canonical text, not numbers: an omitted
  * level() is already resolved to c(level) in validate, so the set is a no-op on those runs,
  * and skipping it keeps wooldid from touching the session level or the restore global on any
  * run that did not ask for a different one. That guard is only safe because the shell drops a
  * stale WOOLDID_LEVEL0 before calling the worker; without that drop a pre-existing global is
  * restored over the caller's level
  if `level' != 0 & "`wdrepmode'" == "" & "`level'" != strofreal(c(level), "%9.0g") {
    global WOOLDID_LEVEL0 = strofreal(c(level), "%9.0g")
    set level `level'
  }
  local wdlvl = c(level)
  local wdlvltxt = cond(mod(`wdlvl',1)==0, strofreal(`wdlvl'), subinstr(strofreal(`wdlvl',"%9.0g"), ".", "p", .))


  ***************************************************************************************************
  ******************************  Initialize and Process Command Input ******************************
  ***************************************************************************************************
  * This section converts user input into actionable information and checks for validity of the user input.



 * set emptycells to drop -- greatly improves performance since structure of the reghdfe matrix
 * involves lots of empty cells in the interaction term.
 * note: set emptycells is program-scoped - stata automatically restores the caller's
 * value when wooldid exits, including on error paths (cf. StataCorp's anova.ado);
 * no manual capture/restore is needed here
 set emptycells drop


  * extract the regression weights variable and setup macros for handling weights; if no weight variable, create one. require weights to be non-negative everywhere
  local w `exp'

  * hand the shell what it needs to orchestrate the rerandomization loop (the
  * loop lives in the shell for compiled-size reasons; the c_local blanket excludes
  * the if/weight pieces, so they are echoed here)
  if "`randinf'`bootstrap'" != "" {
    if "`randinf'" != "" c_local wdp_on 1
    if "`bootstrap'" != "" c_local wdb_on 1
    c_local wdp_if `"`if'"'
    c_local wdp_wt `weight'
    c_local wdp_wx `w'
  }
  local weightinserter [`weight' = `w']
  * fw is parseable so that a typed fweight meets this refusal
  if "`weight'" == "fweight" {
    dis as error "{p 0 4 2}Error: wooldid does not accept fweights. Specify aweights or pweights.{p_end}"
    exit 198
  }
  if "`w'" == "" {
    tempvar w
    qui gen `w' = 1
    local weightinserter
    local weight iw
    * when weights are absent, we need to tell what kind of weights margins should use
    * iw in margins is treated like fw w/o the N adjustment
    * that's desirable for our purposes
  }





  ***************************************************************************************************************
  ******************************  PRODUCE IN-SAMPLE INDICATOR / HANDLE MISSINGS  ********************************
  ***************************************************************************************************************


  * create a variable signifying sample membership and update it to reflect restrictions imposed by the user in "`if'"
  * as well as the following restrictions: non missing i & t identifiers, non missing outcomes, non-missing weights, weights are positive and exceed zero, non missing controls, non missing cluster variables,
  * note: the loop below extends the non-missingness restriction to the variables inside fe(), controls(), and the other passed varlists (factor notation stripped)
	tempvar ifvar
  if "`if'" != ""{
		qui gen `ifvar' = `if'
  }
  else{
		qui gen `ifvar' = 1
  }

	* the exact-one rule: wooldid keeps the rows where the if() expression equals exactly 1.
	* it is what keeps a bare flag variable's missing and out-of-range values out of the
	* sample, and all six forwarded copies of the expression share it (dropcount below,
	* wooldid_validate's ifassert, rictl's insmp, rirun's and bootrun's smp), so the
	* estimation sample, the randomization design and the bootstrap frame agree. the rows the
	* rule alone removes are named and counted here: count off `ifvar' rather than off
	* (`if') so the count is exactly what the rule did, and count BEFORE the markout replace
	* below, which would zero these rows for an unrelated reason. wdvifexcl is initialised
	* here so the fold at the dropped-observation site is well-formed on every path. body in
	* a subprogram: the worker is at the size ceiling
	local wdvifexcl 0
	if "`if'" != "" wooldid_ifrule , ifv(`ifvar')

	* save this for counting to see if we drop observations
	local dropcount ((`if') == 1)
	if "`if'" == "" local dropcount (1 == 1)

  * i, t, y, and the weight variable must all be non missing. weights must exceed 0 to be included. a loop below imposes similar requirements for control variables and the continuous treatment variable
  qui replace `ifvar' =  0 if `i' >= . | `t' >= . | `y' >= . | `w' >= .  | `w' <= 0

  * sanitize controls passed that may contain factor variable notation
  local loopablecontrols
  foreach factorvarspossible in fe controls      {
    local processtemp ``factorvarspossible''
    local processtemp = subinstr("`processtemp'","#"," ",.)
    local processtemp = subinstr("`processtemp'","i."," ",.)
    local processtemp = subinstr("`processtemp'","c."," ",.)
    * a term still carrying a factor-variable operator the three strips above do not know
    * (ib2.g, ibn.g, b2.g) is not a valid expression, so the markout below would die on it
    * with Stata's bare r(198); mark such a term out on its base variable, as reghdfe does.
    * a term that already evaluates (a plain name, o.x, a time-series operator on tsset
    * data) is left exactly as it was, so no spelling that ran before changes its sample
    local wdmoterms
    foreach wdmot of local processtemp {
      if strpos("`wdmot'", ".") {
        cap count if `wdmot' >= .
        if _rc {
          cap fvrevar `wdmot', list
          if _rc == 0 local wdmot `r(varlist)'
        }
      }
      local wdmoterms `wdmoterms' `wdmot'
    }
    local loopablecontrols `loopablecontrols' `wdmoterms'
  }

  local checkclus
  if "`cluster'" != "`i'" local checkclus `cluster'

  local checklattice
  if wordcount("`lattice'") == 1   local checklattice `lattice'

  * normally, it is ok to have missing values in the sg variable -- we only produce estimates for flagged sg groups
  * not so if using sg to do a triple diff - here, missing values actually are an issue
  * that said, we aren't really implementing that at this time
  foreach mustbenonmissingvar in `checkclus'  `loopablecontrols' `contreat' `checklattice'   `woolcontrols' {
    qui replace `ifvar' = 0 if `mustbenonmissingvar' >= .
  }


  local ifstatement `ifvar' == 1

  * the integer gate on i, t and ttre and the i-positivity screen live in wooldid_intgate, and
  * read the rows estimation can use: `ifstatement' folds the markout above, so a bad code
  * confined to rows it drops (a missing outcome, a missing control) is not refused. the
  * positivity screen is gated on `safetyinput', the user's own safety() value, not on the
  * working `safety' that is rewritten to off whenever contreatwithin accompanies contreat().
  * the relaxation contreatwithin needs is of the estimability screens, and an
  * identifier-domain assert is no more an estimability screen than the variable count at the
  * maxvar preflight is. without it an `i' of 0 completes with rc 0 and no message of any
  * kind, while -1 dies inside Stata's factor-variable machinery with r(452) rather than
  * wooldid's own named error. skipped inside replications: a bootstrap draw keeps i or
  * re-codes it to consecutive positive integers and keeps t and each unit's onset, and a
  * randomization inference keeps i and t and reassigns onsets drawn from the randomization design rows,
  * which the gate also reads under randinf()
  if "`wdrepmode'" == "" wooldid_intgate , ivar(`i') tvar(`t') ttrevar(`ttre_asgiven') ifs(`ifstatement') si(`safetyinput') `=cond("`randinf'" != "", "ri", "")' clus(`cluster') ifr(`if') ct(`=cond("`contreatcontrols'" != "", "`contreat'", "")')


  *********************************************************************************************************************************
  ******************************  PROCESS EVENT STUDY INFO, ESTIMABILITY CHECKS, FORM TREATMENT DUMMIES ***************************
  *********************************************************************************************************************************
  * In this section, we form treated_cohort X treated_period dummies
  * and also figure out how large the panel is and how many observations we have across specific time periods - imposing
  * estimability constraints where appropriate.
  * We do this differently depending on if we are using a fixed or an pooled reference period.

  gstats sum `t' if `ifstatement', meanonly
  local maxyearobserved = r(max)
  local minyearobserved = r(min)
  tempvar ttre

  * create a modified version of the period-of-treatment-onset variable ttre
  * the modified version will treat cohorts with treatment onsets a set distance (specified in oostreatedcontrols)
  * from the end of the sample identically as to units that are never treated at all
  qui gen double `ttre' = `ttre_asgiven' if `ttre_asgiven' <= `maxyearobserved' + `oostreatedcontrols' & `ifstatement'

  * the _i/_t construction below assumes cohort-level timing - exactly one treatment onset
  * per unit. rows of the same i carrying different onsets, or a mix of missing and non-missing
  * onsets, are silently re-timed row by row: part of the unit joins the control pool or a
  * second cohort, shifting event-study horizons and pre-trends with no error. detect on the
  * internal `ttre' (the window screen above normalized extended missings to sysmiss) over the
  * screened estimation sample - exactly the rows the construction reads. all missing flavors
  * fold to one sentinel value so all-missing (never-treated) units pass while mixed
  * missing/nonmissing within a unit fails.
  * skipped inside a replication (`wdrepmode'), per the rule stated at the head of this
  * program and already applied at the event-study block below: a replication is read for
  * its coefficients, and this check cannot newly fail there. under bootstrap re-id `i' is
  * rebuilt as group(__wdbns, `i'), which is finer than the original, so onset-constancy
  * within the new `i' follows from constancy within the old one; under randinf() with
  * clusters inside cohorts every row of a rebuilt `i' carries the same drawn onset, by
  * construction.
  * the observed run still performs the full check with its full message.
  if "`safetyinput'" != "off" & "`wdrepmode'" != "1" {
    tempvar f13ttremin f13ttremax
    qui gegen double `f13ttremin' = min(cond(`ttre' >= ., -8.9884656743115785e+307, `ttre')) if `ifstatement', by(`i')
    qui gegen double `f13ttremax' = max(cond(`ttre' >= ., -8.9884656743115785e+307, `ttre')) if `ifstatement', by(`i')
    cap assert `f13ttremin' == `f13ttremax' if `ifstatement'
    if _rc != 0 {
      tempvar f13badi
      qui gen double `f13badi' = `i' if `f13ttremin' != `f13ttremax' & `ifstatement'
      qui gstats sum `f13badi', meanonly
      local f13badid = strtrim(string(r(min), "%18.0g"))
      dis as error "{p 0 4 2}Error: the treatment onset variable `ttre_asgiven' is not constant within `i' (e.g., see `i' level: `f13badid'). To ignore this error, specify safety(off).{p_end}"
      exit 459
    }
    qui drop `f13ttremin' `f13ttremax'
  }

  * prepare the _i and _t variables, which are cohort and time variables where non-treated-unit non-treated-times are all pooled
  * noting that "non-treated-times" should be extended here to actually mean "any time period for treated units in its reference period"
  tempvar _i
  tempvar _t

  * we begin by handling the case where the user wants the comparison period to be the beginning of the sample, possibly multiple such periods
  if "`esfixedbaseperiod'" != "esfixedbaseperiod" {
    * relative-time construction lives in wooldid_reltime to keep the worker under Stata's
    * compiled-program size limit; _t, _i, ifvar and ttre are mutated in place under the
    * caller's tempvar names and the four window locals come back by c_local
    wooldid_reltime , ivar(`i') tvar(`t') ttrevar(`ttre') ifv(`ifvar') relt(`_t') relid(`_i') epre(`esprelength') epost(`espostlength') ifs(`ifstatement') tt(`timetrends') sfty(`safety') ct(`contreat') cw(`contreatwithin')
  }
  else{
    * enter the es fixed base period case - esfixedbaseperiod
    * by default, estimates are relative to the first time period prior to treatment (-1);
    * values above -1 are rejected in wooldid_validate
    * we also modify esprelength to stretch to the relative period
    if `esrelativeto' < -1 & `esprelength' > 0 & `esprelength' < abs(`esrelativeto') {
      local esprelength = abs(`esrelativeto') -1
    }
    if `esprelength' >= abs(`esrelativeto') & "`timetrends'" == "timetrends" local ++esprelength

    local refperiod = `esrelativeto'

    qui gen `_t' = `t' - `ttre' if `ifstatement'


    * the calendar-support screen runs FIRST, before the reference checks.
    * support-first is a fixed point: support is furnished only by never-treated rows,
    * which the reference screens never drop, so running support first cannot create new
    * unsupported periods. the reverse order could delete a group's only reference row AFTER
    * that group had passed the reference check, sending a structurally broken sample
    * downstream to die opaquely at the dropped-dummy screen (r322) - or run silently
    * wrong under safety(off) on some shapes
    * produce a check that each relative time effect is estimable in that there is an untreated cohort for it
    * controlcheck2 will be 1 if there is at least one in sample non treated unit in a given period
    * this logic works b/c we are in esfixedbaseperiod land and we really do care about each period - we aren't pooling anything
    * as above, don't do this if only using within-treated cohort continuous treatment variation
    if "`contreatwithin'" == "" {
      tempvar controlcheck
      tempvar controlcheck2
      qui gen `controlcheck' = `ttre' ==. & `ifstatement'
      qui gegen `controlcheck2' = max(`controlcheck') if `ifstatement' , by(`t')
      qui replace `ifvar'  = 0 if `controlcheck2' == 0
      if "`safety'" != "off"  {
        cap assert `controlcheck2' != 0
        if _rc != 0 {
          wooldid_lead dis as text "{p 0 4 2}Caution: estimability checks found time periods exist in sample without a control unit, causing them to be dropped.{p_end}"
          if "`contreat'" != "" dis as text "{p 0 4 2}If intending to only use within treated-cohorts variation in your continuous treatment variable, specify option contreatwithin to avoid these checks.{p_end}"
        }
      }
      qui drop `controlcheck' `controlcheck2'
    }

    * update _t and ttre
    qui replace `_t' = . if `ifvar' == 0
    qui replace `ttre'  = . if `ifvar' == 0


    * check whether the reference period exists for a given cohort; if not, the cohort is
    * not used. ttre was set missing above on support-dropped rows, so those rows do not
    * count as observed reference rows
    tempvar refperiodobserved_temp
    tempvar refperiodobserved
    qui gen `refperiodobserved_temp' = `_t' == `refperiod' if `ifstatement' & `ttre' != .
    qui gegen `refperiodobserved' = max(`refperiodobserved_temp') if `ifstatement' & `ttre' != ., by(`i')
    qui drop `refperiodobserved_temp'
    qui replace `ifvar' = 0 if `refperiodobserved' == 0  & `ttre' != .
    * update _t and ttre
    qui replace `_t' = . if `ifvar' == 0
    qui replace `ttre'  = . if `ifvar' == 0


    * if using time trends, you need to see a reference period block that is 2 periods in length; drop units where this is impossible
    if "`timetrends'" == "timetrends" {
      tempvar ttrefperiodobserved_temp
      tempvar ttrefperiodobserved
      qui gen `ttrefperiodobserved_temp' = `_t' == `refperiod' -1 if `ifstatement' & `ttre' != .
      qui gegen `ttrefperiodobserved' = max(`ttrefperiodobserved_temp') if `ifstatement' & `ttre' != ., by(`i')
      qui drop `ttrefperiodobserved_temp'
      qui replace `ifvar' = 0 if `ttrefperiodobserved' == 0  & `ttre' != .
    }
    * update _t and ttre
    qui replace `_t' = . if `ifvar' == 0
    qui replace `ttre'  = . if `ifvar' == 0

    * grab information about range of _t
    qui gstats sum `_t' if `ifstatement', meanonly
    * abs() here and `max(0, -r(min))' in wooldid_reltime's pooled twin are deliberately
    * different. this form is safe only under esfixedbaseperiod: the reference-period
    * screen above zeroes ifvar for every unit that does not observe _t == esrelativeto,
    * and esrelativeto is rejected above -1, so every treated unit reaching this line has
    * a realized _t <= -1 and r(min) <= -1, and the two expressions agree. the twin guards
    * against an onset-period gap or an off-grid onset leaving r(min) positive, where
    * abs() would invent a pre-window nothing realizes; that cannot happen here. do not
    * change this one to match the twin
    local min_t = abs(r(min))
    local max_t = r(max) + 1


    * set _t into all positive terms to allow usage in regressions
    qui replace `_t' = `_t'+ `min_t' + 1

    *redefine the ref period macro for future use and then do a little bit of housekeeping
    * LOAD-BEARING: wooldid_sglbl recovers the relative periods from margins' column names by
    * this same identity (relyr = t - min_t - 1); if this definition moves, that subprogram
    * must move with it
    local refperiod = `esrelativeto'+`min_t'+1
    qui drop `refperiodobserved'
    if "`timetrends'" == "timetrends" qui drop `ttrefperiodobserved'


    * check that there is a real sample in that someone, somewhere, has a pre-period and a post period
    if "`safety'" != "off"   {
      qui  gstats sum `_t'  if `ifstatement' & `ttre' != ., meanonly
      local failure 0
      cap assert r(N) != 0
      if _rc != 0 local failure 1
      cap assert r(min) <= `refperiod'
      if _rc != 0 local failure 1
      cap assert r(max) > `refperiod'
      if _rc != 0 local failure 1
      if `failure' == 1 dis as error  "{p 0 4 2}Error: cannot find sufficient pre- and post-treatment periods for the treated units.{p_end}"
      if `failure' == 1 exit 459
    }
    * send _t to 0  when we want it to be  a comparison period
    qui replace `_t' = 0 if (`_t' == . | `_t' == `refperiod' ) & `ifstatement'
    if "`timetrends'" == "timetrends" qui replace `_t' = 0 if `_t' == `refperiod' - 1 & `ifstatement'

    * produce modified identifiers
    * _i is unit identifiers that are positive integers if i is ever treated in sample and 0 otherwise
    qui gen double `_i' = `i' if  `_t' > 0 & `_t' < . & `ifstatement'
    qui replace `_i' = 0 if `_i' == . & `ifstatement'


    **** gather some event study info
    local espre = min(`min_t', `esprelength')
    local espl = min(`max_t', `espostlength')
    * end data setup work in the case using  a fixed base period

    * when making horizons, non-fixed base will always present all horizons flagged by _t, since it only generates flags if they will be used
    * not so when picking a fixed base -- _t will take on many values the user may or may not be interested in reporting
    * in that case, horizon = 1 might not be of any interest
    * so what you want to start at is   1+`min_t' - `espre'
  }

  * this is needed for correctly rendering tables / looping through the right number of horizons
  local horizonstarter = 1 + `min_t' - `espre'
  if "`esfixedbaseperiod'" == "" local horizonstarter 1


  ******* given the above processing and estimability checks, do we still have a control group?
  * note that the checks above should already trigger if you don't have a treatment group
  * do not check for contreatwithin b/c you don't expect a control group in that case
  if "`safety'" != "off"  & "`contreatwithin'" == "" {
    qui count if `ttre' == . & `ifstatement'
    if r(N) == 0 {
      dis as error  "{p 0 4 2}Error: you have no never-treated control group and no not-yet-treated control group whose treatment falls outside the sample window.{p_end}"
      dis as error  "{p 0 4 2}To ignore this error, specify safety(off) or modify the sample window manually.{p_end}"
      exit 459
    }
  }

  ****** after the above estimability checks and processing, does the SG variable have surviving members?
  * while we're at it, figure out how many levels the sg variable takes on during the treatment period - will be useful down the line

  * subgroup-domain validation lives in wooldid_sgdom (worker compiled-size headroom); the
  * gate is kept here and sglist comes back by c_local, as does wcsplit (1 when a subgroup
  * splits a cell whose woolcontrols() cell slopes would otherwise be absorbed)
  local wcsplit
  if "`subgroups'" != "" wooldid_sgdom , sg(`subgroups') ivar(`i') tvar(`t') ttrevar(`ttre') ifs(`ifstatement') si(`safetyinput') relt(`_t') rm(`wdrepmode') `makecfxplotsbysg' wcs(`=cond("`woolcontrols'" != "" & "`woolcabs'" == "" & "`makecfxplots'" == "", "1", "")')






  *********************************************************************************************************************************
  ***********************************  PRODUCE LATTICE FOR CONTREAT, CONTINUOUS TREATMENT VARIABLES  ******************************
  *********************************************************************************************************************************

  * first, create targetflag, a variable that is 1 in relative periods for which we are interested in producing treatment effects, and 0 otherwise
  * this ends up being needed in various places as a matter of convenience in building the regressions as well as elsewhere in making these variables
  tempvar targetflag
  qui gen `targetflag' = `_t' > 0 & `_t' < . if `ifstatement'

  * the dose-variation estimability check. a treated cohort-
  * period cell whose dose takes one value has no identified dose slope, and its rows would
  * enter the ame as zeros at full weight. such cells are dropped here, on every fit, before
  * the lattice is built; replications included, since a draw or a rerandomization forms its own
  * cells. a cell after onset whose dose is zero throughout is one of them; a cell before onset
  * whose dose is zero throughout is never dropped (see the helper). under untreatedZero only
  * the zero cells after onset are checked, and refused unless safety(off): its all-zero cells
  * before onset are the reference, and a constant nonzero cell there stops in wooldid_ccscreen
  * (the dropped-dummy error without a lattice, the lattice within-piece refusal with one). the
  * body is in wooldid_dosecells (worker size headroom); the count comes back for
  * e(contreat_ndropcells)
  local wdctndrop 0
  if "`contreat'" != "" wooldid_dosecells , ct(`contreat') ui(`_i') ut(`_t') tf(`targetflag') tv(`t') ttrev(`ttre') ifv(`ifvar') si(`safetyinput') rm(`wdrepmode') cc(`contreatcontrols')



  * prepare the continuous treatment materials  - this must be done after ttre is fully updated and bad treatments are missinged out
  * lattice is a thing that allows piecewise estimation of the effect of your continuous treatment
  * you can pass through any lattice variable you like, or autogenerate one
  * if you autogenerate, the key concepts here are:
  * latticenum tells us how many chunks to split the sample into for the piecewise continuous treatment function
  * latticetype -- specifies how to compute quantiles. all implies over the whole sample, otherwise they are calculated within subsets of the sample specified by the by variable.
  *     e.g., if baseX is specified, quantiles are formed in a base period and the boundaries in the base period are used to define the lattice everywhere
  * the code block below handles autogenerating: it is largely a matter of generating percentiles within the correct group of variables
  * note that piecewise functions threaten the concept of derivatives, so don't expect clean interpretation of AMEs when using a lattice

  local latticevar
  local latticepart2hash
  local latticepart1hash
  local contreatinj

  * note that this thing will first work on making lattices
  * then work on making the continuous treatment variable text will add it to the regression
  if "`contreat'" != "" {
    * work on the lattice
    if "`lattice'" != ""  {
      * wordcount = 2 implies generate a lattice; wordcount of 1 means you just had the name of the lattice var directly passed through
      if wordcount("`lattice'") == 2 {
        * ignore weights in lattice percentile computation - useful in some situations where weights are not very uniform
        local latticeweightinserter `weightinserter'
        if "`latticeignoreweights'" == "latticeignoreweights" local latticeweightinserter
        * a bootstrap replication on the count or bayes leg carries its resample as a weight, the
        * base weight times the multiplicity. only the base weight is ignored: the bins are the
        * quantiles of the resample, so the multiplicity (a count or the Dirichlet mass) stays in
        if "`latticeignoreweights'" != "" & "`wdrepmode'" != "" & "`wdreplw'" != "" local latticeweightinserter [aw=`wdreplw']

        * begin specifying commands to construct the different types of lattice variables / create ancillary supporting variables
        tempvar latticevar
        local byable
        local xtileif
        if "`latticetype'" == "baseTreated" local xtileif & `ttre' != .
        if "`latticetype'" == "baseTreatedPost" local xtileif & `t' >= `ttre' & `ttre' != .
        if "`latticetype'" == "baseTreatedPre" local xtileif & `t' < `ttre' & `ttre' != .
        if "`latticetype'" == "baseTreatedRef" local xtileif & `t' < `ttre' & `ttre' != . & `_t' == 0
        if "`latticetype'" == "byCohort" local byable `i'
        if "`latticetype'" == "byTime" local byable `t'
        if "`latticetype'" == "byCohortByTime" local byable `i' `t'
        if  "`latticetype'" == "byTreated" | "`latticetype'" == "byTreatedByTime" {
          tempvar evertreated
          qui gen `evertreated' = `ttre' != .
        }
        if   strpos("`latticetype'", "byTtre")!=0 {
          tempvar modified_ttre
          qui gen double `modified_ttre' = `ttre'
          qui replace `modified_ttre' = `minyearobserved' if `ttre' == .
          * minyearobserved is just any value not appearing in ttre; ttre is guaranteed to not include that value
        }
        if "`latticetype'" == "byTreated" local byable `evertreated'
        if "`latticetype'" == "byTreatedByTime" local byable  `evertreated' `t'
        if "`latticetype'" == "byTtre" local byable `modified_ttre'
        if "`latticetype'" == "byTtreByTime" local byable  `modified_ttre' `t'

        * make the 'base' style lattices - these compute percentiles in the specified base period (treated units only, treated units post treatment, treated units pre treatment)
        * base type needs to be handled special b/c we code this variable with a loop through the grabbed list of percentiles
        * for the others, we just use a percentile generator to create them under the specified conditions
        if "`latticetype'" == "baseTreatedPost" | "`latticetype'" == "baseTreated" | "`latticetype'" == "baseTreatedPre" | "`latticetype'" == "baseTreatedRef" {
          gquantiles `contreat' `latticeweightinserter' if `ifstatement' `xtileif', _pctile   nquantiles(`latticenum')
          gen `latticevar' = 1
          forval latticecase = 2(1)`latticenum'{
            local percentiletograb = `latticecase'-1
            qui replace `latticevar' = `latticevar' + 1 if `contreat' > r(r`percentiletograb')
          }
        }
        else {
          if "`latticetype'" != "all" qui gquantiles `latticevar' = `contreat' `latticeweightinserter' if `ifstatement' , xtile nquantiles(`latticenum') by(`byable')
          if "`latticetype'" == "all"  qui gquantiles `latticevar' = `contreat' `latticeweightinserter' if `ifstatement' ,   nquantiles(`latticenum') xtile
        }
        qui replace `latticevar' = 0 if `latticevar' == . & `ifstatement'
        * null lattice points are sent to 0
      }
      else{
        local latticevar `lattice'
      }
      * build some macros for inserting the lattice variable where needed
      local latticepart2hash ##i.`latticevar'
      local latticepart1hash #i.`latticevar'
      if "`contreatcontrols'" == "untreatedZero" tempvar latuz
      if "`contreatcontrols'" == "untreatedZero" wooldid_latuz , lat(`latticevar') cp(`latuz') tf(`targetflag') ifs(`ifstatement')
      if "`wdrepmode'" != "" wooldid_dosepieces , lat(`latticevar') ct(`contreat') ui(`_i') ut(`_t') tf(`targetflag') ifv(`ifvar') cc(`contreatcontrols') cp(`contreatpoly')
    }
    else{
      local latticepart2hash
      local latticepart1hash
    }

    * lattice is done, work on making the continuous treatment variable work
    * finish up making contreatadder - the code chunk that injects into the regression statement the correct variables needed for estimating continuous treatment effects
    * an important part of this is partialling out the base effect of the continuous treatment variable in a fashion that is invisible to margins
    * that is to say, when we control for the continuous treatment variable outside of the treated/pre-treated observations, we don't want that to contribute to treatment effect estimation
    * we can do that by creating a ringer variable that is equal to contreat but with a different name, or by pushing stuff into the absorb() command
    * we handle requests for contreat polynomials using c.#c. interactions so that the polynomial terms are legible to margins; we don't care about doing so for the ringer variable though
    * the ringer copies must be double: gen defaults to float, and a float-truncated copy of a
    * double contreat is only approximately collinear with it, weakening the engineered
    * collinearity drop that keeps the base effect out of the margins-visible terms
    tempvar ringer
    qui gen double `ringer' = `contreat'
    local contreatpolypart c.`contreat'
    local ringerpoly c.(`ringer'
      if `contreatpoly' > 1 {
        forval polycount = 2(1)`contreatpoly' {
          local contreatpolypart `contreatpolypart'##c.`contreat'
          tempvar ringer`polycount'
          qui gen double `ringer`polycount'' = `ringer'^`polycount'
          local ringerpoly `ringerpoly' `ringer`polycount''
        }
      }
    local ringerpoly `ringerpoly')
    local contreatinj   `latticepart2hash'##`contreatpolypart'
    local ringerinj   `latticepart1hash'#`ringerpoly'
    * the macros above will be used for constructing the contreatcontrols below and the main regression statement
    * this parens below closes the if contreat == contreat if statement
  }
  * a subgroup the dose drops above left with no treated post-treatment row is refused here;
  * not in a replication (see wooldid_sgleft)
  if "`subgroups'" != "" & "`contreat'" != "" & "`wdrepmode'" == "" wooldid_sgleft , sg(`subgroups') sgl(`sglist') tf(`targetflag') tv(`t') ttrev(`ttre') ifs(`ifstatement')




  *******************************************************************************************************************
  ******************************  HANDLE CONTROLS, CRITICALLY, THE CONTREATCONTROLS  ******************************
  *******************************************************************************************************************

  ************ HANDLE REGULAR CONTROLS ****************
  * direct controls and direct fe don't require modification

  * woolcontrols(): Wooldridge's covariate terms. For each control x: i-by-x and t-by-x slopes, and
  * on every non-reference cohort-period cell a slope on x', x less its weighted mean within the
  * cell (the terms and the arithmetic are in wooldid_woolc). The layout, `wclay': full (the
  * default) absorbs all three, so margins switches only the cell dummies; fallback, taken when
  * a read covers part of a cell (makecfxplots, or a subgroup that splits a cell), keeps the cell
  * slopes as regressors switched by margins and absorbs the rest; noabsorb absorbs none.
  * `woolabs' replaces the plain i and t fixed effects in absorb(), `woolabsc' holds the absorbed
  * cell slopes, `interinject' the fallback's cell-slope regressors and `woolslp' noabsorb's
  * regressors (cell slopes, t slopes, i slopes). The sample is final here, and every
  * replication de-means on its own cells and weights
  local interlist
  local interinject
  local woolslp
  local woolabs i.`i' i.`t'
  local woolabsc
  local woolzero
  local wclay
  if "`woolcontrols'" != "" {
    local wclay full
    if "`makecfxplots'`wcsplit'" != "" local wclay fallback
    if "`woolcabs'" == "noabsorb" local wclay noabsorb
    local wck 0
    local wcxp
    local wcxz
    foreach wcv of local woolcontrols {
      local ++wck
      tempvar wcp`wck' wcz`wck'
      local wcxp `wcxp' `wcp`wck''
      local wcxz `wcxz' `wcz`wck''
    }
    tempvar wcid
    wooldid_woolc , iv(`_i') tv(`_t') tf(`targetflag') wt(`w') ifs(`ifstatement') ui(`i') ut(`t') xv(`woolcontrols') xp(`wcxp') xz(`wcxz') cid(`wcid') mode(`wclay') fe(`fe')
  }


  * handle the time trend option
  local trendinjector
  * the trend enters through a mean-centered double copy of t: with raw calendar codes
  * the demeaned i.i#c.t columns lose all precision and the trends go numerically inert
  * (silently - rc 0, no caution; measured as low as t ~ 5e5, panel-dependent), and even
  * at 4-digit years the raw form drifts under affine shifts of t where the centered
  * form is exactly shift-invariant. centering is a pure reparameterization absorbed by
  * the unit intercepts; measured movement on ordinary panels is machine precision.
  * t is used as a continuous regressor NOWHERE else - every other formula use is
  * factor/absorb/grouping and must stay raw
  if "`timetrends'" == "timetrends" {
    tempvar tcen
    qui gstats sum `t' if `ifstatement', meanonly
    qui gen double `tcen' = `t' - r(mean)
    local trendinjector i.`i'##c.`tcen'
  }
	*note that we dont absorb this - pooled continuous variabels is a tricky matter sometimes


  ************** CREATE CONTREAT CONTROLS ***********
  * this covers how we control for continuous treatment/treatment intensity outside of treated/pre-treatment observations
  * we probably want to control for the continuous treatment variable in a flexible way, possibly in a way that varies by period or by cohort or by period separately in the treatment and control groups
  * this section enables that by creating appropriate controls (using alternate varnames or absorb, so as to remain invisible to margins)
  * with interactions to allow the specified degree of flexibility - eg, have controls vary by period vs by cohort vs etc.

  if "`contreatcontrols'" != ""   {
    * setup missing helper variables (only if not created earlier)
    if strpos("`contreatcontrols'" , "byTreated" ) != 0 & strpos( "`latticetype'" , "byTreated") == 0  {
      tempvar evertreated
      qui gen `evertreated' = `ttre' == .
    }
    if strpos("`contreatcontrols'" , "byTtre" ) != 0 & strpos("`latticetype'", "byTtre")==0{
      tempvar modified_ttre
      qui gen double `modified_ttre' = `ttre'
      qui replace `modified_ttre' = `minyearobserved' if `ttre' == .
      * minyearobserved is just any value not appearing in ttre; ttre is guaranteed to not include that value
    }

    * initialize. ccringerhead / ccringerheadabs / ccringertail are the pieces the two
    * spellings are composed from at the end of this block (see the note there)
		local contreatcontrolinserterFE
		local contreatcontrolinserter
		local contreatcontrolinserterABS
		local ccringerhead
		local ccringerheadabs
		local ccringertail

    * handle basic, byTreated, byTtre, and byCohort in order since these are successively more intensive and supersede each other

    * basic just partials out the baseline effect of your contreat control. implicitly, this effect is pooled in your control group and reference period
    * this text initializes the pooled ringer terms of contreatcontrolinserterFE (an explicit regressor list) whenever basic is requested - with or without a lattice; with a lattice the lattice##ringer
    *     twin below is added as well, so the base dose slope is partialled out within each lattice level
    * and also initializes them this way under poisson, whose ppmlhdfe paths below can carry these terms as explicit regressors rather than inside absorb(), in which case this section being included
    * is necessary in order to correctly manipulate ppmlhdfe's collinearity drop rule (nothing in an HDFE absorb is dropped b/c of collinearity with something outside it)
    * re: the nature of the manipulation, specifying null##ringer and lattice##ringer (as opposed to ringer alone or lattice#ringer) -- and doing so explicitly, rather than
    *     implicitly like in the other control types -- ensures that the base level of contreat gets partialled out. if not specified, it does not always get partialled out, and
    *     instead one of the contreat control coefficients gets dropped for colinearity instead
    if strpos("`contreatcontrols'",  "basic") != 0 | "`poisson'" == "poisson" {
      tempvar null
      qui gen `null' = 1
      local ccringerhead  i.`null'##`ringerpoly'
      local ccringerheadabs  i.`null'##`ringerpoly'
			if "`latticepart2hash'" != "" {
			  local ccringerhead `ccringerhead'  i.`latticevar'##`ringerpoly'
			  local ccringerheadabs  i.`latticevar'##`ringerpoly'
			}
			*using latticepart2hash as a check here is arbitrary and a different lattice byproduct could be used
    }

    * built on top of the initialized contreatcontrolinserterFE terms -- add lattice components only if useful
    if strpos("`contreatcontrols'",  "byTreated") != 0  local ccringertail `ccringertail' i.`evertreated'`ringerinj'
    if strpos("`contreatcontrols'",  "byTreated") != 0 & "`latticepart2hash'" != "" local ccringertail `ccringertail'  i.`evertreated'`latticepart2hash'
    if strpos("`contreatcontrols'",  "byTtre") != 0  local ccringertail `ccringertail' i.`modified_ttre'`ringerinj'
    if strpos("`contreatcontrols'",  "byTtre") != 0  & "`latticepart2hash'" != "" local ccringertail `ccringertail'  i.`modified_ttre'`latticepart2hash'
    if strpos("`contreatcontrols'",  "byCohort") != 0  local ccringertail `ccringertail'  i.`i'`ringerinj'
    if strpos("`contreatcontrols'",  "byCohort") != 0  & "`latticepart2hash'" != "" local ccringertail `ccringertail'   i.`i'`latticepart2hash'

    * handle by period - this is in addition to, not in lieu of the others
    if strpos("`contreatcontrols'",  "byTime") != 0  local ccringertail `ccringertail' i.`t'`ringerinj'
    if strpos("`contreatcontrols'",  "byTime") != 0  & "`latticepart2hash'" != "" local ccringertail `ccringertail'     i.`t'`latticepart2hash'

    * ---- two spellings of this control set, because the engines consume it two different
    * ways. `ringer' is a bit-exact double copy of the dose, so the pooled
    * i.`null'##c.(ringer) set is a numerical twin of columns the margins-visible block
    * already carries through its ## chain (c.`contreat', and with a lattice i.lattice and
    * i.lattice#c.`contreat'). it adds no rank, but inside absorb() it still adds a slope that
    * reghdfe counts in df_a, so absorbing a redundant copy shrinks the residual df and moves
    * every att-row se, t, p and interval, plus rmse, F, r2_a and ll_0, by about 0.14-0.25%.
    * point estimates, ll, rss, r2 and N do not move either way.
    * the rule: absorb the finest ringer partition requested and only that one. the pooled
    * i.`null'## set is redundant as soon as any other ringer set is absorbed (the lattice
    * twin, or any byX - byX carries the lattice inside `ringerinj'), and the lattice twin is
    * redundant as soon as a byX one is, so it is correct and free only on plain basic with
    * neither a lattice nor a byX. `ccringertail' is non-empty exactly when a byX was asked
    * for, because every byX adds its ringer term, which is what makes it the test here. the
    * finest set that survives partials the base dose slope out exactly as the pooled one
    * does, within a finer cell, and it is still spelled explicitly.
    * engine-conditioned: the thinning applies ONLY to what goes inside absorb(). on every
    * path that passes these terms as explicit regressors - ccnoabsorb and the ppmlhdfe
    * rc-3200 fallback - the i.`null'## spelling is load-bearing
    * for the collinearity drop order, since nothing in an HDFE absorb is dropped for
    * collinearity with something outside it but an explicit regressor certainly is; those
    * paths keep reading `contreatcontrolinserterFE', which is the full set
    local contreatcontrolinserterFE `ccringerhead' `ccringertail'
    if "`ccringertail'" != "" local ccringerheadabs
    local contreatcontrolinserterABS `ccringerheadabs' `ccringertail'


    * in terms of interpreting these control measures, note that allow each cohort to have its own contreat control function can have some interesting consequences
    * more aggressive controlling can reduce the amount of cross-group comparisons that occur
    * adding byTime implicitly says "compare the contreat effect in treated units in period 1 to controls in period 1"
    * but allowing contreat effects to vary by cohort and period simultaneously would not have this effect


    * if always zero when not treated, the only thing to do is not control for anything! this results in no contreat controls
    * it is implemented via modifying the contreatinj statement and just not having contreatcontrols of any kind
    if "`contreatcontrols'" == "untreatedZero" {
      * ---- untreatedZero. Two parts. ----
      *
      * The injection. Each polynomial degree becomes its own #-joined,
      * cell-interacted term, spelled with a single # against the cell so that no pooled
      * c.x main effect is ever created, while c.x#c.x stays legible to margins for dydx.
      * A ##-joined polynomial placed behind one # would instead expand left-associatively
      * (cell#c.x##c.x) into a pooled c.x column, which under untreatedZero is exactly the
      * thing the option exists to exclude: the dose is zero off treated cells, so that
      * column is collinear with the cell#dose set, rank does not rise, and the engine pays
      * for it by dropping a cell slope. At contreatpoly(1) the loop body never runs.
      local uzdeg c.`contreat'
      local contreatinj `latticepart1hash'#`uzdeg'
      if `contreatpoly' > 1 {
        forval uzp = 2(1)`contreatpoly' {
          local uzdeg `uzdeg'#c.`contreat'
          local contreatinj `contreatinj' i.`_i'#i.`_t'#i.`targetflag'`latticepart1hash'#`uzdeg'
        }
      }
      local contreatinj `contreatinj' i.`_i'#i.`_t'#i.`targetflag'`latticepart1hash'
      *
      * The baseline dose control. The gate above builds the pooled ringer under
      * poisson even without basic (ppmlhdfe's paths can carry it as an explicit regressor).
      * That manipulation presupposes a pooled c.contreat column in the margins-visible
      * block to partial out; under untreatedZero the injection above spells every dose term
      * with a single #, so there is none, and the ringer stops being a numerical twin and
      * becomes a real, exactly-collinear column. The engine then drops a cell slope to pay
      * for it, margins never toggles the ringer, and att and every post-treatment ES_att row
      * silently lose the pooled slope while ame becomes mean(beta) - beta(dropped cell). On
      * the absorbing ppmlhdfe path the ringer sits inside absorb(), the pooled slope is
      * partialled out first, and under a homogeneous effect the visible cell slopes - hence
      * ame - go to EXACTLY ZERO. So untreatedZero, the option whose whole purpose is to
      * control for nothing, would acquire the one control it exists to exclude.
      * Cleared HERE rather than by excluding untreatedZero from the gate above (the two are
      * identical in effect) because a future edit to that gate
      * cannot reopen this.
      local contreatcontrolinserter
      local contreatcontrolinserterFE
      local contreatcontrolinserterABS
    }

  }

  if "`ccnoabsorb'" == "ccnoabsorb"   {
		local contreatcontrolinserter `contreatcontrolinserterFE'
		local contreatcontrolinserterFE
		* and with it the absorb spelling: under ccnoabsorb the whole set is an explicit
		* regressor, so nothing is left for absorb() to take
		local contreatcontrolinserterABS
	}
  * poisson on plain basic: ppmlhdfe's slope preconditioner fails r(3200) on the one-level
  * pooled i.`null'## set inside absorb(), so pass it as the explicit regressors the rc-3200
  * fallback below uses, in the same order
  if "`poisson'" == "poisson" & "`null'" != "" {
    if trim(itrim(`"`contreatcontrolinserterABS'"')) == trim(itrim("i.`null'##`ringerpoly'")) {
      local contreatcontrolinserter `contreatcontrolinserterFE'
      local contreatcontrolinserterFE
      local contreatcontrolinserterABS
    }
  }
  * the same preconditioner fails r(3201) ("vector required") on any absorbed factor that
  * carries two or more slopes: it indexes the levels-by-slopes matrix of per-level sums as
  * if it were a vector. wooldid builds such terms itself: under contreatpoly(2+) with a
  * lattice or a byX control (i.lat##c.(r r2), i.byx#c.(r r2)), and under woolcontrols() of
  * two or more variables (i.i##c.(x1 x2), i.t##c.(z1 z2), and in the default layout the cell
  * slopes i.cell#c.(x1' x2')). one slope on a factor of two or more levels
  * passes, so such a term can be split into one term per slope, i.f##c.x1 i.fcopy#c.x2, the
  * same columns, with the slopes entered explicitly where the split does not work. the two
  * classes are handled differently.
  * the dose polynomial: r and r^2 are nearly collinear inside a lattice bin or byX group
  * (correlation .9998 on the test data), and two separate absorbed slope sets on the same
  * factor send the fixed-effect solver into alternating projections that barely converge.
  * split this way, runs whose explicit spelling takes 1-9 seconds take 19 seconds to 15
  * minutes, and the slowest returns an ame about 47 times the explicit one. so the dose-control set goes in
  * explicitly, as under ccnoabsorb and with the same spelling, and absorb() takes nothing
  * from it. nothing else about ccnoabsorb applies (the local itself is untouched). a
  * one-level lattice with contreatpoly(2+) takes this same explicit command up front,
  * uncautioned, rather than failing r(3200) and recovering through the fallback below.
  * woolcontrols(): its terms are absorbed by design, so they are split. the copies are clones
  * of the term's first factor variable; a split slope on a copy has no intercept, so reghdfe's
  * degrees-of-freedom check for it looks for an all-zero slope rather than a constant one. the
  * split spelling feeds both ppmlhdfe calls (the rc-3200 fallback below moves only the dose
  * controls out of absorb()). a term with one slope is never rewritten. user fe() terms need
  * none of this: fe() is a factor varlist, so Stata has already expanded i.f#c.(x1 x2) into
  * one term per slope
  local woolabsPPML `woolabs'
  local woolabscPPML `woolabsc'
  if "`poisson'" == "poisson" {
    foreach wdsl in contreatcontrolinserterABS woolabsPPML woolabscPPML {
      if strpos(`"``wdsl''"', "c.(") == 0 continue
      local wdslin ``wdsl''
      local wdslout
      local wdslhit 0
      while `"`wdslin'"' != "" {
        gettoken wdslt wdslin : wdslin, bind
        local wdslp = strpos(`"`wdslt'"', "c.(")
        local wdslv
        if `wdslp' > 3 local wdslv = substr(`"`wdslt'"', `wdslp' + 3, strlen(`"`wdslt'"') - `wdslp' - 3)
        local wdslhead = substr(`"`wdslt'"', 1, max(`wdslp' - 1, 0))
        if `: word count `wdslv'' < 2 | substr(`"`wdslhead'"', 1, 2) != "i." | strpos(`"`wdslhead'"', "#") == 0 {
          local wdslout `wdslout' `wdslt'
          continue
        }
        local wdslhit 1
        if "`wdsl'" == "contreatcontrolinserterABS" continue
        local wdslf = substr(`"`wdslhead'"', 3, strpos(`"`wdslhead'"', "#") - 3)
        local wdslrest = subinstr(substr(`"`wdslhead'"', strpos(`"`wdslhead'"', "#"), .), "##", "#", 1)
        gettoken wdslx wdslv : wdslv
        local wdslout `wdslout' `wdslhead'c.`wdslx'
        foreach wdslx of local wdslv {
          tempvar wdslcp
          qui clonevar `wdslcp' = `wdslf'
          local wdslout `wdslout' i.`wdslcp'`wdslrest'c.`wdslx'
        }
      }
      if `wdslhit' & "`wdsl'" == "contreatcontrolinserterABS" {
        * the ccnoabsorb spelling. inserter is empty here: only untreatedZero, ccnoabsorb and
        * the plain-basic block above fill it, and each of them empties the absorb spelling
        local contreatcontrolinserter `contreatcontrolinserterFE'
        local contreatcontrolinserterFE
        local contreatcontrolinserterABS
      }
      else if `wdslhit' local `wdsl' `wdslout'
    }
  }






  ***************************************************************************************************
  ********************************         ESTIMATE THE MODELS        *******************************
  ******************************* (And Extract Information From Them) *******************************
  ***************************************************************************************************

  if "`verbose'" == "verbose" dis as text "{p 0 4 2}Wooldid is now estimating its regression.{p_end}"

  * handle SEs
  * granular-i guidance + maxvar preflight, both skipped under safety(off). counting is
  * tag-based (no level lists in macros, which do not survive huge cardinality). the
  * preflight uses the exact treated interaction-cell count (distinct (_i,_t) pairs, x2
  * under contreat for the dose slopes), a lower bound on the regression's variable demand,
  * so an early refusal can only fire when the late r(907) was certain anyway.
  * the gate reads the user's own safety() value, not the working copy: contreatwithin with
  * contreat() rewrites the working copy to off (wooldid_validate), and the relaxation that
  * needs is of the estimability screens, not of a variable count - while the preflight is
  * the difference between an early named error and a late r(907) mid-estimation.
  * skipped inside a replication, per the rule at the head of this program: a replication is
  * read for its coefficients alone. the count there is NOT bounded by the observed run's:
  * under the bootstrap re-id leg `i' is rebuilt as group(__wdbns, `i'), so a replicate that
  * draws the treated clusters more than once carries more treated (i,t) cells than the
  * observed run.
  * the skip is harmless all the same: a replicate past maxvar fails with r(907) instead of
  * this named refusal, and is excluded as a failed replication either way, so the skip only
  * changes which error ends it. every si8* local is consumed inside this block, so gating it
  * leaves nothing undefined downstream.
  if "`safetyinput'" != "off" & "`wdrepmode'" != "1" {
    tempvar si8tag
    qui gegen byte `si8tag' = tag(`i') if `ifstatement'
    qui count if `si8tag' == 1
    local si8ilev = r(N)
    cap drop `si8tag'
    qui gegen byte `si8tag' = tag(`_i' `_t') if `ifstatement' & `_i' != 0
    qui count if `si8tag' == 1
    local si8cells = r(N)
    cap drop `si8tag'
    * the variable-count bound this screen refuses on. the levels of `i' and `t' are handed to
    * reghdfe/ppmlhdfe's absorb() and never materialise, so the run is charged for its cells only.
    * the multiplier: the bound reads m*si8cells + 200, and bisecting si8cells against a fixed
    * maxvar brackets both parts: at maxvar 2048 the break sits between si8cells 900, which runs,
    * and 927, which returns r(907), on reghdfe and ppmlhdfe alike, which puts m in (1.85, 2.05]
    * and the constant in (194, 248] - so 2 is the only integer that fits, and 200 is a fair
    * charge for the rest. under contreat() the break sits in the same place, so the factor is a
    * flat 2: charging 4 per cell would refuse a contreat run at si8cells 500 that completes.
    local si8demand = `si8cells'*2 + 200
    if `si8ilev' > 250 {
      wooldid_lead dis as text "{p 0 4 2}Caution: the cohort (i) variable `i' takes `si8ilev' distinct values, which can severely slow wooldid and consume lots of memory. Consider using treatment onset groups as your i variable, and specifying fe(`i').{p_end}"
    }
    if `si8demand' > c(maxvar) {
      dis as error "{p 0 4 2}Error: this specification will breach the current maxvar limit; at least `si8demand' variables are needed. Please either raise the maxvar limit or reduce the number of needed variables.{p_end}"
      exit 907
    }
  }

  * byCohort point-identification screen (see wooldid_amescreen mode bycoh).
  * Pre-estimation, always-on when byCohort+contreat are active (the pre-treatment-
  * period sufficiency errors' sibling, one layer down: rows can exist while the
  * baseline dose slope's identifying VARIATION does not). A replication skips it and the
  * screen below only on its engine's leave, granted where neither can fail (wooldid_refatom).
  if strpos("`contreatcontrols'", "byCohort") != 0 & "`contreat'" != "" & "`wdrefskip'" == "" {
    tempvar amebtouse
    qui gen byte `amebtouse' = (`ifstatement')
    wooldid_amescreen , mode(bycoh) tcell(`_t') esamp(`amebtouse') contreat(`contreat') iorig(`i') tvar(`ttre')
    if r(fail) == 1 exit 459
    cap drop `amebtouse'
  }

  * the same point-identification screen for the other contreatcontrols types.
  * Unconditional, exactly like the byCohort sibling above and for the same reason - what
  * is at stake is point identification, not a variance - and deliberately not gated on
  * safety() or carved out under contreatwithin; see the mode's own header. untreatedZero
  * is not screened: it defines the reference dose to be zero rather than estimating a
  * slope off it, so it has no reference pool to exhaust, and it is the remedy the byTime
  * message points at.
  if "`contreat'" != "" & "`contreatcontrols'" != "" & "`wdrefskip'" == "" {
    tempvar ccrtouse
    qui gen byte `ccrtouse' = (`ifstatement')
    wooldid_amescreen , mode(ccref) tcell(`_t') esamp(`ccrtouse') contreat(`contreat') tvar(`ttre') timevar(`t') types(`contreatcontrols') ccrtol(1e-5)
    if r(fail) == 1 exit 459
    cap drop `ccrtouse'
  }

  * IM geometry screen.
  *
  * impvalues is Ibragimov-Muller inference, which needs G separate per-cluster estimates.
  * wooldid reads its G "per-cluster estimates" off one fitted model (margins ... over(cluster)),
  * which stands in for separate fits only while each cluster's read depends on coefficients
  * identified inside that cluster's own treated data. Where several clusters share the same
  * levels of i the reads are re-weightings of the same coefficients, so the reported standard
  * error shrinks with the count of cluster labels rather than with the information they carry:
  * on a balanced design with n units per i-level it is multiplied by exactly sqrt((K-1)/(nK-1)).
  * Coverage of the nominal 95% interval is then 0.38 for a cluster nested inside i and 0.25 for
  * one crossing it, on draws where the analytic interval covers 0.93 and 0.96.
  *
  * The counts are taken over targetflag == 1, not over all of `ifstatement'. Every IM
  * over(cluster) read is a margins subpop restricted to the treated event window, so a
  * never-treated row contributes to no cluster's read. Counting it makes the screen fire on a
  * perfectly sound geometry: the common idiom that pools every never-treated unit into a single
  * i code (gen cohid = cond(ttre == ., 1, ttre - 2000)) gives that one i level a row in every
  * cluster, and the screen would flag a run whose inference is bit-identical across
  * cluster(cohid), cluster(state) and a 48-level split. targetflag is the whole event window,
  * pre and post, so it is the union of those subpops - do not narrow it to t >= ttre, which
  * would drop the pre-window reads.
  *
  * The predicate is sufficient, not necessary: nesting guarantees the per-cluster reads are
  * linearly independent, but a panel where a couple of units change cluster mid-panel
  * (migration, a crosswalk revision, a firm changing owner) straddles without meaningfully
  * damaging the inference - se ratio 0.968 against the geometry the screen permits - and still
  * trips it. The screen runs under every safety() setting, so that case is refused too.
  * Cost, on the shipping form at 500 i-levels x 50 clusters: 0.100 s at 200k rows, 0.131 s at
  * 1M, 0.785 s at 5M - two gtools tag passes over the treated rows only, and only under
  * impvalues.
  if "`impvalues'" != "" & "`cluster'" != "" {
    tempvar imvtag
    qui gegen byte `imvtag' = tag(`i') if `ifstatement' & `targetflag' == 1
    qui count if `imvtag' == 1
    local imvni = r(N)
    cap drop `imvtag'
    qui gegen byte `imvtag' = tag(`i' `cluster') if `ifstatement' & `targetflag' == 1
    qui count if `imvtag' == 1
    local imvnic = r(N)
    cap drop `imvtag'
    if `imvni' > 0 & `imvnic' > `imvni' {
      dis as error "{p 0 4 2}Error: impvalues cannot be used with cluster() variables finer than `i', or which crosscut `i'.{p_end}"
      exit 459
    }
  }

  * pretrendtest() screen: with analytic clustered SEs clustered at the level of the cohort
  * variable i or above, the saturated cohort-by-period cell dummies force each cell's
  * residuals to sum to zero within its own cluster, so the CRVE cannot capture the
  * within-cluster cross-horizon variation its joint pre-trend test depends on (rejection rates of
  * 11-66% at nominal 5%, persisting at large cohort counts and large cells). Runs under
  * every safety() setting and only cautions (why: at the caution below); it reads neither
  * safety local.
  * The two nesting counts run over targetflag == 1, the treated event-window rows that carry
  * the cell dummies, as the impvalues screen's counts above do: the never-treated pool coded
  * as one i level (the help's and the guide's idiom) sits in every cluster, so counted over
  * all of `ifstatement' it hides a design in which every treated cohort nests in the cluster.
  * bootstrap carve-out: under bootstrap wooldid_ptp reads the bootstrap e(V_es_*), so the
  * screen does not apply. randinf() refuses pretrendtest() at parse time.
  local jtcoarse
  if "`pretrendtest'" != "" & "`bootstrap'`randinf'" == "" {
    local jtclusvars `cluster'
    local jtcoarse
    foreach jtcv of local jtclusvars {
      cap confirm variable `jtcv'
      if _rc != 0 continue
      tempvar jtt
      qui gegen byte `jtt' = tag(`i') if `ifstatement' & `targetflag' == 1
      qui count if `jtt' == 1
      local jtni = r(N)
      cap drop `jtt'
      qui gegen byte `jtt' = tag(`i' `jtcv') if `ifstatement' & `targetflag' == 1
      qui count if `jtt' == 1
      local jtnic = r(N)
      cap drop `jtt'
      if `jtni' > 0 & `jtnic' == `jtni' & "`jtcoarse'" == "" local jtcoarse `jtcv'
    }
    if "`jtcoarse'" != "" {
      * caution rather than refuse: the comparator packages run their pre-trend tests at
      * panel-level clustering with no gate, and wooldid's own help twice recommends the
      * clustering that trips this condition, so a hard error would send users into a
      * documented dead end. The caution states what is wrong with the covariance; the
      * number is the user's to weigh.
      wooldid_lead dis as text "{p 0 4 2}Caution: pretrendtest() with analytic SEs clustered at or above the level of the cohort variable i; the joint test's covariance will probably be degenerate.{p_end}"
    }
  }

  local vcespecifier
  if "`robust'" == "robust" local vcespecifier vce(robust)
  if "`cluster'" != "" local vcespecifier cluster(`cluster')

  * Regression: reghdfe, or ppmlhdfe under poisson

  *Re regtol - it is set to 9 by default, is is the reghdfe default.
  * ppmlhdfe specification is different from reghdfe b/c it is more hostile to partialling out continuous variables
  * ppmlhdfe requires d for predict, which margins requires
  * the fit runs once, or twice under woolcontrols() when the engine's final sample (singletons,
  * ppmlhdfe separation) lost some rows of a non-reference cell that keeps others: the cell
  * slopes' x' is then de-meaned again on e(sample) and the model refit once on that sample, so
  * each cell's weighted mean of x' is zero on the rows that enter the regression. In the
  * fallback and noabsorb layouts the x' slopes are regressors and every margins read is
  * unchanged by this (a cell-constant shift of x' is a reparameterization), so only the cell
  * coefficients iteffects reads move and the refit runs only when iteffects is asked for; in
  * the default layout the absorbed slopes make every reported effect depend on it, so it always
  * runs there. The fallback's cell slopes follow the cell dummies, before controls(); under
  * noabsorb every woolcontrols() term follows controls(), in the order cell slopes, t slopes,
  * i slopes, so that in a collinear set the engine drops an i slope, never a cell dummy or a
  * period slope
  local wcifx
  local wcpass 0
  while `wcpass' < 2 {
  local ++wcpass
  if "`poisson'" == "poisson" {
    if "`verbose'" != "" wooldid_vbcmd ppmlhdfe `y' `contreatcontrolinserter' `trendinjector'    i.`_i'#i.`_t'#i.`targetflag'`contreatinj'  `interinject'  `controls'   `woolslp'    `weightinserter'   if   `ifstatement'`wcifx' , absorb(`woolabsPPML' `fe'   `contreatcontrolinserterABS'     `woolabscPPML'  ) `vcespecifier' tol(1e-`regtol') d
    qui cap ppmlhdfe `y' `contreatcontrolinserter' `trendinjector'    i.`_i'#i.`_t'#i.`targetflag'`contreatinj'  `interinject'  `controls'    `woolslp'    `weightinserter'   if   `ifstatement'`wcifx' , absorb(`woolabsPPML' `fe'    `contreatcontrolinserterABS'  `woolabscPPML' ) `vcespecifier' tol(1e-`regtol') d
    if _rc == 3200 {
      if `wcpass' == 1 {
        wooldid_lead dis as text "{p 0 4 2}Caution: initial estimation of ppmlhdfe failed, possibly due to inclusion of an absorbed categorical fixed effect with only 1 level.{p_end}"
        dis as text "{p 0 4 2}Falling back to estimation with ppmlhdfe, with any continuous treatment controls moved out of the absorb() statement and into the main regression.{p_end}"
        dis as text "{p 0 4 2}In principle, this fallback solution should usually yield the same results, but will be computationally less efficient.{p_end}"
      }
      qui ppmlhdfe `y' `contreatcontrolinserter' `contreatcontrolinserterFE'  `trendinjector'  i.`_i'#i.`_t'#i.`targetflag'`contreatinj'  `interinject'  `controls'   `woolslp'    `weightinserter'   if   `ifstatement'`wcifx' , absorb(`woolabsPPML' `fe'  `woolabscPPML' ) `vcespecifier' tol(1e-`regtol') d
    }
    else {
      if _rc != 0 error _rc
    }
  }
  else{
    if "`verbose'" != "" wooldid_vbcmd reghdfe `y' `contreatcontrolinserter' `trendinjector' i.`_i'#i.`_t'#i.`targetflag'`contreatinj'  `interinject'  `controls'   `woolslp'   `weightinserter'   if   `ifstatement'`wcifx' , absorb(`woolabs' `fe'     `contreatcontrolinserterABS'   `woolabsc'  ) `vcespecifier' tol(1e-`regtol')
    qui reghdfe `y' `contreatcontrolinserter' `trendinjector'  i.`_i'#i.`_t'#i.`targetflag'`contreatinj'  `interinject'  `controls'   `woolslp'     `weightinserter'   if   `ifstatement'`wcifx' , absorb(`woolabs' `fe'     `contreatcontrolinserterABS'   `woolabsc'  ) `vcespecifier' tol(1e-`regtol')
  }
  if `wcpass' == 1 & "`woolcontrols'" != "" & ("`wclay'" == "full" | "`iteffects'" != "") {
    tempvar wces
    qui gen byte `wces' = e(sample)
    wooldid_woolc , iv(`_i') tv(`_t') tf(`targetflag') wt(`w') ifs(`ifstatement') ui(`i') ut(`t') xv(`woolcontrols') xp(`wcxp') xz(`wcxz') cid(`wcid') mode(`wclay') es(`wces')
    if "`wcrefit'" == "1" {
      local wcifx " & `wces'"
      continue
    }
  }
  local wcpass 2
  }
  * from here on vcespecifier only feeds e(wdid_vcespec), the header's Standard Errors field.

  * save the model; will be useful later
  * register the data-variable obligation with the shell's error-path cleanup epilogue
  * before storing: _ppmlhdfe_d already exists in the data at this point, and est sto
  * itself can fail (a real trigger: the estimates directory at Stata's 300-store limit),
  * which would otherwise leak the variable through an unregistered window
  if "`poisson'" == "poisson" global WOOLDID_CLEANUP $WOOLDID_CLEANUP ppml
  qui est sto `wdfm'
  global WOOLDID_CLEANUP $WOOLDID_CLEANUP `=cond("`wdrepmode'" != "", "repmodel", "fullmodel")'
  if "`verbose'" == "verbose" dis as text "{p 0 4 2}Wooldid has finished regression estimation and is preparing to begin margins calculations.{p_end}"

	* check on dropped obs
	* `dropcount' is the same exact-one expression the sample rule uses, so on its own it
	* cannot see the rows that rule alone removed - an if() expression taking values outside
	* {0,1} (say flag in {1,2}) names rows that never enter the sample. add those rows so
	* e(N_dropped) matches its documented definition. no double count: a row with `ifvar'
	* outside {0,1} has (`if') != 1 in double as well, so `dropcount' is false there.
	* wdvifexcl is 0 whenever the if() expression is a comparison, i.e. on every ordinary if()
	qui count if `dropcount' & e(sample) == 0
	local droppedobs = r(N) + `wdvifexcl'

  * grab some items from the model - sample indicator variable, residual degrees of freedom, etc
  tempvar esamp
  qui gen byte `esamp' = e(sample)
  local df_r = e(df_r)
  if "`poisson'" != "" {
    qui count if `esamp' == 0 & `targetflag' == 1 & `w' > 0 & `ifstatement'
    if r(N) > 0 wooldid_lead dis as text "{p 0 4 2}Caution: ppmlhdfe excluded `r(N)' treated observation(s) from the estimation sample.{p_end}"
  }
  * one cluster leaves e(df_r) = 0, and margins then dies r(125) under a caution blaming
  * continuous treatment; stop here with the reason instead. ppmlhdfe posts no
  * e(df_r) at all (missing, which `< 1' reads as false), so under poisson the cluster
  * count is the test: e(N_clust) is unposted on an unclustered run and that clause is then
  * false too. fast mode asks margins for no variance and may proceed
  if "`fastnose'" == "" & (`df_r' < 1 | e(N_clust) < 2) {
    if e(N_clust) < 2 dis as error "{p 0 4 2}Error: too few clusters.{p_end}"
    else dis as error "{p 0 4 2}Error: the model leaves no residual degrees of freedom ({bind:e(df_r) = `df_r'}).{p_end}"
    exit 459
  }

  * the structural cell-containment predicate. Fires only with contreat + a cluster-type
  * VCE, never under fastnose (no variances) or impvalues (IM dispersion inference is valid
  * under containment). When it fires, every downstream ame-family capture nulls its se/t/p/ci
  * cells (the existing sentinel machinery renders them as missing SEs), the ame-side V_es
  * tests are skipped, and e(V_es_ame*) is withheld while e(b_es_ame*) still posts (a
  * plain bootstrap() then posts the replication covariance in its place, wooldid_bootwire).
  * Under default safety, outside bootstrap() and randinf(), a firing run stops with the
  * containment error instead (below).
  * the cluster variable(s) actually in play, whichever syntax asked for them
  local amescrubclus `cluster'
  local amescrub 0
  if "`contreat'" != "" & "`impvalues'" == "" & "`fastnose'" == "" {
    if "`amescrubclus'" != "" {
      wooldid_amescreen , mode(detect) icell(`_i') tcell(`_t') tflag(`targetflag') esamp(`esamp') clusvars(`amescrubclus') contreat(`contreat')
      local amescrub = r(fire)
      local amencells = r(ncells)
      * the containment refusal. It reads the predicate computed just above, on the realized
      * estimation sample, so it costs nothing and cannot disagree with the withholding it
      * explains. Observed run only: a replication inherits the user's safety() and must
      * never stop on geometry the observed run was allowed (a bootstrap draw or a rerandomization
      * can contain a cell the observed sample did not). Not under bootstrap() or randinf()
      * (impvalues and fast mode never reach this call). Gated on safetyinput, the user's own
      * value: contreatwithin rewrites the working safety to off to relax the estimability
      * screens, not this inference screen.
      * A firing run that is not refused prints the caution, except a bootstrap() run,
      * whose ame rows carry bootstrap inference: under ritstat the pivot is
      * the analytic ame standard error, so the ame rows come back blank and the caution is
      * what says why, and the analytic standard errors reported beside the
      * randomization inference p-values are the withheld ones
      if `amescrub' == 1 & "`wdrepmode'" == "" {
        if "`safetyinput'" != "off" & "`bootstrap'`randinf'" == "" {
          dis as error "{p 0 4 2}Error: `amencells' treated i-t cell(s) lie completely within a single cluster, probably preventing valid analytic estimation of SEs for AME estimates. Specify safety(off) to proceed anyway.{p_end}"
          exit 459
        }
        if "`bootstrap'" == "" {
          wooldid_lead dis as text "{p 0 4 2}Caution: `amencells' treated i-t cell(s) lie completely within a single cluster, probably preventing valid analytic estimation of SEs for AME estimates.{p_end}"
        }
      }
    }
  }

  * catch a covariance that carries no identified variance and say so. two ways in: Stata
  * substitutes an exactly zero matrix for one it judges non-symmetric or highly singular,
  * and the quiet estimation call swallows its only warning; or the sandwich is rank
  * deficient in every direction and returns residue below a relative floor. one caution
  * covers both. detection and the caution are unconditional outside fast
  * mode, and the run continues with the estimates it has. Not under impvalues: every standard error that run reports is the Ibragimov-Muller one, formed from the spread of the per-cluster estimates, and nothing it prints or stores reads this covariance; in the design the option is meant for (each cluster holding its own treated and control rows) the stage-1 covariance is degenerate by construction, and the caution would say no standard errors could be estimated above a table of valid ones
  if "`fastnose'" == "" & "`impvalues'" == "" {
    wooldid_amescreen , mode(vzero)
    local wdvz  = r(vzero)
    if `wdvz' == 1 {
      wooldid_lead dis as text "{p 0 4 2}Caution: the estimation command returned a degenerate variance-covariance matrix; no standard errors could be estimated.{p_end}"
    }
  }

  *****************************************************************************************************************
  ******************************  PRODUCE THE WEIGHTS FOR CREATING VARIOUS OUTCOMES  ******************************
  *****************************************************************************************************************
  * special weights are required to go beyond a simple ATT; this generates them
  * note: constructed after estimation, on the realized estimation sample (esamp), so that cell/cohort
  * normalizations only count observations that actually entered the regression (estimators can drop
  * observations - e.g. reghdfe singletons, ppmlhdfe separation - after the initial sample screens)

  ***** begin manufacturing weights to produce averages of interest
  * 4 weight concepts to target
  * att is the "do nothing but use sample weights" weight
  * att_i says give the average of cohort-specific effects, obtaining said effects using sample weights
  * att_it says "calculate cohort-period specific effects using weights, then average those"
  * att_itime says "calculate cohort-period specific effects using weights, then average those by cohort, then average the cohort averages"

  foreach item in tag posttreatment   w_per_it w_per_i  t_per_i   w_att  w_att_it w_att_i w_att_itime   {
    tempvar `item'
  }

  * create necessary supporting object for computing att_i and att_itime weights
  * this object is 1 if in the treated period for treated units,
  * 2 if in the pre-treatment period for treated units and we are reporting effects for that time period
  * 0 if in the pre-treatment period for treated units and we are not reporting effects for that period (i.e., the reference period)
  * 3 if untreated and in sample
  * 4 if out of sample
  if "`att_i'" == "att_i" | "`att_itime'" == "att_itime" {
    qui gen `posttreatment' = `t' >= `ttre' if `esamp' == 1
    * `_t' != 0 alone is the treated-and-flagged test here (targetflag is defined from
    * precisely that expression); do not add an `_i' != 0 term to it. Within esamp == 1 the
    * row is inside ifstatement, and both reference regimes (the fixed-base one above and
    * the wooldid_reltime twin) have already driven every unflagged or reference `_t' to 0,
    * so `_t' is never missing here and `_t' != 0 implies `_t' > 0, which implies
    * `_i' == `i'. For any i != 0 the two conditions coincide; they differ only at i == 0,
    * where the extra term would silently drop a treated cohort labelled 0 from the
    * pre-treatment classification, making pretreatment:att_i and pretreatment:att_itime
    * depend on how the cohorts happen to be labelled.
    qui replace `posttreatment' = 2 if `t' < `ttre' & `ttre' != . & `_t' != 0 & `esamp' == 1
    qui replace `posttreatment' = 3 if `ttre' == .  & `esamp' == 1
    qui replace `posttreatment' = 4 if `posttreatment' == .
  }

  * this variable helps count the number of i-t cells that exist in various subsets - useful for att_itime weights
  if "`att_itime'" == "att_itime" {
    qui gegen `tag' = tag(`i' `t') if  `esamp' == 1
    qui replace `tag' = 0 if `tag' == .
  }

  * generate some inputs for weights calculation
  * w_per_it contains the amount of weight falling into each i-t cell
  * w per i gives the total amount of sample weight associated for each i falling into the categories specified by posttreatment
  * t per i is the total number of periods appearing for i in each posttreatment-defined period
  * in each case, we only make the input if needed for a weight type the user actually requested
  * that said, we always produce w_att_it whenever a non att weight is requested, since they are needed for the event horizon estimates and sometimes for histogram
  if "`att_it'" == "att_it" | "`att_itime'" == "att_itime" | "`att_i'" == "att_i" qui gegen `w_per_it' = total(`esamp' * `w')  , by(`i' `t')
  if "`att_i'" == "att_i"  qui gegen `w_per_i' = total(`w'*`esamp')      , by(`posttreatment' `i')
  if "`att_itime'" == "att_itime" qui gegen `t_per_i' = total(`tag')    , by(`posttreatment' `i')

  * att requires no special weights - it gets to stay as the given weight (w)
  * dividing w by w_per_it weights all i-t cells equally, but still lets w be influential within i-t cells (att_it)
  * dividing w by total w in i weights all i equally, but still lets w be influential within i-t cells and across i-t cells within i (att_i)
  * dividing w by total w in i-t cells * number of t in the i, yields w_att_itime. this lets w be influential inside i-t cells, but then
  *        weights every i-t cell equally when contributing to estimates of i-specific effects, which are themselves then averaged

  if "`att_i'" == "att_i" {
    qui gen double `w_att_i' = `w'/`w_per_i'
    qui replace `w_att_i' = 0 if `w_att_i' == .
    qui drop `w_per_i'
    qui drop  `posttreatment'
  }

  if "`att_itime'" == "att_itime" {
    qui gen double `w_att_itime' = `w'/(`w_per_it'*`t_per_i')
    qui replace `w_att_itime' = 0 if `w_att_itime' == .
    qui drop `tag' `t_per_i'
    qui cap drop  `posttreatment'
  }

  if "`att_it'" == "att_it" | "`att_itime'" == "att_itime"  | "`att_i'" == "att_i" {
    qui gen double `w_att_it' = `w'/`w_per_it'
    qui replace `w_att_it' = 0 if `w_att_it' == .
    qui drop `w_per_it'
  }

  * generate w_att whenever att is requested
  if "`att'" == "att" qui gen double `w_att' = `w'

  * some comments on the weights:
  * provided each i is always wholly contained in a given sg, we have no issues using these weights for sg purposes
  * since we don't allow fw type weights, weight scale here actually doesn't matter - no need to multiply weights by scalar adjustment factors
  * for event study estimates, note that att_i and att_itime are not conceptually all that sensible --
  *       we substitute att_it for them since it retains a spirit of 'all same across i'

  * save the name of the current frame  - will be useful going forward
  qui frame
  local defaultframe `r(currentframe)'

  * create the matrix relyrcolumn containing all relative periods of interest appearing in the regression - needed for constructing the results
  * do this by processing the column names of e(b)
  if `espre' + `espl' > 0 {
    local relyrlist
    tempname relyrcolumn
    local bvars: colnames e(b)
    local horizlist
    local horizonend = `horizonstarter' + `espre' + `espl' -1
    forval horiz = `horizonstarter'(1)`horizonend' {
      if regexm("`bvars'","[0-9].`_i'#`horiz'.`_t'#1.`targetflag'") {
        * the above regular expression resolves to 1 only if you see the following:
        * (anynumber not followed by a o or a b)._it#(horiz)._t#1.targetflag   <- so a valid, included in the model estimate at the given horizon
        local relyr = `horiz'-`min_t'-1
        local horizlist `horizlist' `horiz'
        if "`relyrlist'" != "" local relyrlist `relyrlist' , `relyr'
        if "`relyrlist'" == "" local relyrlist `relyrlist' `relyr'
      }
    }
    if "`relyrlist'" == "" {
      * no treated unit realizes any requested relative period: name the window and what the
      * sample actually contains instead of letting matrix () die with a bare r(198).
      * two causes, and the message must not blame the wrong one: either the sample has no
      * treated observation at any requested relative period, or it has them and the fitted
      * model carries no matching coefficient (the treatment terms were absorbed or dropped)
      local wdreal
      local wdhit 0
      qui levelsof `_t' if `_t' > 0 & `_t' < ., local(wdtl)
      foreach v of local wdtl {
        local wdreal `wdreal' `=`v' - `min_t' - 1'
        if `v' >= `horizonstarter' & `v' <= `horizonend' local wdhit 1
      }
      if `wdhit' {
        dis as error "{p 0 4 2}Error: the fitted model carries no estimable treatment-effect coefficient at any of the requested event-study relative periods. Check your specified controls and fixed effects.{p_end}"
        exit 459
      }
      dis as error "{p 0 4 2}Error: no treated unit is observed at any of the requested event-study relative periods.{p_end}"
      exit 459
    }
    matrix `relyrcolumn' = (`relyrlist')'
  }


  * here, we check and see if the main treatment effects have been dropped from the regression for multicollinearity - my tests for this are imperfect, but still useful
  * amevoid and the scrub column floor are consumed downstream
  * unconditionally, so they are initialized outside the safety gate
  local amevoid 0
  local amescrublo 2
  * the collinearity screens live in wooldid_ccscreen (worker compiled-size headroom). it is
  * called at every safety() setting: si() hands in the user's own value, which gates every
  * screen there except the lattice within-piece refusal, and sw() hands in the working value,
  * which contreatwithin sets to off to skip the dropped-dummy scan. pm() hands in randinf(),
  * which the replications' option string strips, so it is nonempty on a randinf() observed
  * run alone
  wooldid_ccscreen , iv(`_i') tv(`_t') tf(`targetflag') wt(`w') es(`esamp') ifs(`ifstatement') mint(`min_t') ui(`i') ut(`t') lat(`lattice') ct(`contreat') cc(`contreatcontrols') ics(`interlist') icn(`woolcontrols') icz(`woolzero') icv(`=cond("`wclay'" == "noabsorb", "`wcxz'", "")') wfe(`fe') wca(`=cond("`wclay'" == "full" | "`wclay'" == "fallback", "1", "")') sw(`safety') si(`safetyinput') `verbose' `poisson' `fastnose' latv(`latticevar') rm(`wdrepmode') pm(`randinf')




  **** extract important parameters from the model  - N, R2, etc
  * first, extract general parameters of interest from the regression
  local N = e(N)
  local Nclus = e(N_clust)
  local ll = e(ll)
  local ll_0 = e(ll_0)
  local rmse = e(rmse)
  local rss = e(rss)
  if "`poisson'" == "poisson" {
    local r2pseud = e(r2_p)
    local chi2 = e(chi2)
  }
  else {
    local r2 = e(r2)
    local r2adj = e(r2_a)
    local r2_within = e(r2_within)
    local r2_withinadj = e(r2_a_within)
    local F = e(F)
  }






  ***************************************************************************************************
  ***********************  ATT(g,t) BUILDING BLOCKS (iteffects)  ********************************
  ***************************************************************************************************
  * runs inside the "clean e() window": the stage-1 model stored above is still the ACTIVE e()
  * here, so this reads e(b)/e(V)/e(sample) directly - no restore, no e-class command, and no
  * effect on anything downstream. binary designs only (wooldid_validate refuses contreat):
  * the <g>._i#<t>._t#1.targetflag coefficients ARE the cohort-by-relative-period effects on
  * the regression scale. the name parse and table assembly live in the wooldid_gtx mata
  * function at the bottom of this file to conserve worker compiled-size headroom.
  local gtn 0
  local gtndegen 0
  if "`iteffects'" != "" {
    tempvar gtin gttag gtnob gtw1 gtw2 gtw3 gtw4
    qui gen byte `gtin' = e(sample) & `targetflag' == 1
    qui gegen double `gtnob' = total(`gtin') if `gtin', by(`_i' `_t')
    local gtj 0
    foreach gtwv in `w_att' `w_att_it' `w_att_i' `w_att_itime' {
      local ++gtj
      cap confirm variable `gtwv'
      if _rc == 0 qui gegen double `gtw`gtj'' = total(`gtwv') if `gtin', by(`_i' `_t')
      else qui gen double `gtw`gtj'' = .
    }
    * cell-containment count (e(it_ncontained)) for the binary designs. a treated cell lying
    * wholly inside one cluster contributes no independent residual unit to the sandwich meat, so
    * its cell standard error sits far below the estimate's true sampling sd and the cell interval
    * does not cover at its nominal level.
    * skipped inside a replication: the replications pass iteffects through repopts, so an
    * ungated screen would cost these passes reps+1 times. unclustered, the count is one
    * tag on `gtnob', which this block already built
    local gtcontain 0
    if "`fastnose'" == "" & "`wdrepmode'" == "" {
      local gtcclus `cluster'
      if "`gtcclus'" != "" {
        tempvar gtccl gtcct
        foreach gtcv of local gtcclus {
          cap drop `gtccl'
          cap drop `gtcct'
          qui gegen double `gtccl' = nunique(`gtcv') if `gtin', by(`_i' `_t')
          qui gegen byte `gtcct' = tag(`_i' `_t') if `gtin' & `gtccl' == 1
          qui count if `gtcct' == 1
          if r(N) > `gtcontain' local gtcontain = r(N)
        }
        cap drop `gtccl'
        cap drop `gtcct'
      }
      * unclustered, the variance is heteroskedasticity-robust, which has the same blind spot for
      * a one-row cell
      else {
        tempvar gtcct2
        qui gegen byte `gtcct2' = tag(`_i' `_t') if `gtin' & `gtnob' <= 1
        qui count if `gtcct2' == 1
        local gtcontain = r(N)
        cap drop `gtcct2'
      }
    }
    qui gegen byte `gttag' = tag(`_i' `_t') if `gtin'
    tempname gtraw gtsed gtm
    cap mkmat `_i' `_t' `ttre' `t' `gtnob' `gtw1' `gtw2' `gtw3' `gtw4' if `gttag' == 1, matrix(`gtraw')
    if _rc == 0 {
      cap matrix `gtsed' = vecdiag(e(V))
      if _rc != 0 matrix `gtsed' = J(1, colsof(e(b)), .)
      local gthstart = 1 + `min_t' - `espre'
      if "`esfixedbaseperiod'" == "" local gthstart 1
      local gthend = `gthstart' + `espre' + `espl' - 1
      mata: wooldid_gtx("`_i'", "`_t'", "`targetflag'", "`gtraw'", "`gtsed'", `min_t', `gthstart', `gthend', "`df_r'", "`gtm'", `wdlvl')
    }
    qui drop `gtin' `gtnob' `gtw1' `gtw2' `gtw3' `gtw4' `gttag'
  }

  **************************************************************************************************
  *****************************         PRODUCE SUMMARY STATS       ********************************
  **************************************************************************************************
  if "`summarystats'" == "summarystats" {

    * include among the summary stats information on size of reference period where relevant
    if "`esfixedbaseperiod'" == "" &  `espre' > 0  {
      qui count if e(sample) & `_t' == 0 & `ttre' < .
      local Npre_trebase = r(N)
      qui count if e(sample) & `_t' != 0 & `ttre' < . & `t' < `ttre'
      local Npre_treused = r(N)
      local Npre_rat = round(100*`Npre_trebase' / (`Npre_trebase' + `Npre_treused'),.01)
      tempvar overt
      qui gen `overt' = `_t' == 0
      qui total `w' if e(sample) & `ttre' < . & `t' < `ttre',over(`overt')
      drop `overt'
      local Wpre_trebase = e(b)[1,2]
      local Wpre_treused = e(b)[1,1]
      local Wpre_rat = round(100*`Wpre_trebase' / (`Wpre_trebase' + `Wpre_treused'),.01)
      qui est restore `wdfm'
    }


    * summary statistics on the outcome variable and the continuous treatment variable (if
    * any) in the estimation sample. the table itself is built in wooldid_sumstat (worker
    * compiled-size headroom); the matrix name is minted here so it survives the call and can
    * be posted as e(summarystats) below
    tempname summarystats
    wooldid_sumstat , ss(`summarystats') y(`y') tvar(`t') ttrevar(`ttre') ct(`contreat') ctc(`contreatcontrols') ctw(`contreatwithin') wi(`weightinserter')
    * NOTE the row names of e(summarystats) are set inside wooldid_sumstat, not here. Do
    * not delete that program's own rownames call on the belief that the caller does it:
    * e(summarystats) would post with r1..r8 instead of the y_*/c_* names that are the only
    * thing identifying which sample each row describes.
    * (The `tempname summarystats' above also overwrites the option macro of the same name,
    * which is why the post gate below tests != "" rather than == "summarystats")
  }


  ****** set some parameters that margins will rely on later
  * poisson reporting scale. every margins call wooldid makes is a plain dydx or dyex of the
  * linear index, so both injectors name predict(xb) unconditionally under poisson and are
  * empty off it. predict() takes margins' chain-rule path; expression() would imply
  * nochainrule (an interpreted pass over the estimation sample per coefficient, 2-10x slower
  * end to end). the chain-rule Jacobian is NOT exact at every level, on either engine: its
  * relative error in a row's SE is about 1e-10/|M|, M = the mean of x'b + _cons over the row's
  * treated observations (1e-6 or less on ordinary data; at most 8e-3 linear and 8e-4 poisson
  * when M lands within 1e-8 of zero), where nochainrule is exact to 2e-13.
  * dyex (dy/dln x) logs the regressor, not the prediction: same form
  local poismarginstext
  local poismarginstextC
  if "`poisson'" == "poisson" {
    local poismarginstext  predict(xb)
    local poismarginstextC predict(xb)
  }




  ******************************************************************************************
  *****************************         PRODUCE HISTOGRAMS       ***************************
  ******************************************************************************************

  * F-collapse: margins evaluates over every row, but inside the collapse's gate every
  * quantity it computes is a cell-level weighted average and the derivative is constant
  * within an (_i, _t, targetflag) cell. So the margins calls below can be handed one row
  * per cell carrying the cell's SUMMED weight. `fcon' is wooldid_validate's realized
  * decision (on by default, off under nofastcollapse or any ineligible option).
  * `preserve' is inline here on purpose - issued inside wooldid_fcol it would unwind at
  * that program's return and every margins call would silently run on full data. The
  * restore twin is likewise inline.
  local fcnoes
  local fconn
  * subgroup runs screen each subgroup margins call for a numerically singular VCE
  * direction (wooldid_fcdeg) until the first flag, which disarms `fcsg'; `fcguard' records
  * it for e(wdid_fcguard) and for the caution printed after the result tables. The run stays
  * collapsed either way.
  * Replications are not screened: they run quietly, so the caution could not be seen
  local fcsg 0
  local fcguard
  if "`fcon'" == "1" {
    preserve
    * with a continuous treatment the surviving row also carries the DOSE, which varies
    * inside a cell, so two things change. (1) the user's cohort variable joins the key: `_i'
    * is `i' only where `_t' > 0 and 0 elsewhere (see its construction above), so without `i'
    * the reference-period rows pool across every cohort sharing an onset, and a read weighted
    * by w_att_it then consumes a mean built under w_att across cohorts whose weights are not
    * proportional. (2) the dose on the
    * surviving row is replaced by the cell's estimand-weighted mean, which is what makes every
    * margins read exact rather than a one-row draw of a within-cell-varying regressor.
    local fckeyx
    local fccont
    * impvalues reads per-cluster effects over(cluster), which the collapse reproduces exactly
    * only when the cluster variable is part of the cell key. The cell count grows only when the
    * cluster is crossed with i
    if "`impvalues'" != "" local fckeyx `fckeyx' `cluster'
    if "`contreat'" != "" {
      local fckeyx `fckeyx' `i'
      * a dose bin splits the cell: lattice() gives each bin its own intercept and slope, and
      * makecfxplots reads its plot bins (cfxlattice() when given, else the lattice) through
      * margins over(). the bin joins the key, so every read stays linear in the dose inside a
      * cell-by-bin group and the surviving row carries its own bin. cfxlattice() without
      * makecfxplots is never read and stays out of the key
      if "`latticevar'" != "" local fckeyx `fckeyx' `latticevar'
      if "`cfxlattice'" != "" & "`makecfxplots'" != "" local fckeyx `fckeyx' `cfxlattice'
      * the ringer (wooldid's double copy of the dose) is averaged the same way: wherever a
      * ringer set is in the model at all - absorbed as `contreatcontrolinserterABS' or
      * carried as an explicit regressor in `contreatcontrolinserterFE' - its level shifts
      * the round-off of every prediction. Unconditional on purpose: the ringer is built
      * whenever contreat() is given, and averaging it costs nothing where it is unused
      local fccont contreat(`contreat' `ringer')
    }
    * woolcontrols(): where the cell slopes are regressors (the fallback and noabsorb layouts)
    * the switched slopes vary inside a cell with x', so the surviving row carries each x' at its
    * weighted mean over the key (a subgroup that splits a cell gets its own piece's mean), which
    * reproduces every read linear in x'. x' is 0 on reference rows. Absorbed, x' enters no read
    if "`interlist'" != "" & "`wclay'" != "full" local fccont contreat(`contreat' `ringer' `interlist')
    wooldid_fcol `esamp' , key(`_i' `_t' `targetflag' `ifvar' `t' `ttre' `subgroups' `fckeyx') wvars(`w_att' `w_att_it' `w_att_i' `w_att_itime') `fccont'
    local fconn = r(ncell)
    * the collapsed rows carry no e(sample) marker, so every call in the window needs
    * noesample; rows in memory ARE the estimation sample (wooldid_fcol keeps on it)
    local fcnoes noesample
    if "`subgroups'" != "" & "`wdrepmode'" == "" local fcsg 1
    if "`verbose'" == "verbose" dis as text "{p 0 4 2}Wooldid is evaluating the margins calls on one row per cell (`fconn' cells).{p_end}"
  }
  else if "`verbose'" == "verbose" {
    * the user's own switch is the reason whenever it is given. an ineligible skip prints
    * nothing by default (e(wdid_fcskip)
    * records it), so the branch below narrates where this run is
    * evaluating, not that a skip happened
    if "`nofastcollapse'" != "" dis as text "{p 0 4 2}Wooldid is evaluating the margins calls on the full data (nofastcollapse).{p_end}"
    else if "`fcskip'" != "" dis as text "{p 0 4 2}Wooldid is evaluating the margins calls on the full data: the default cell collapse does not apply with `fcskip'.{p_end}"
  }

  * plot titles name the quantity. The binary effect and the default dydx dose effect are
  * named Effects; only the dyex dose operator (contreatelasticity) is named, as the
  * semi-elasticity on a linear run and, since under poisson it acts on the linear index, the
  * elasticity there. The ES plots' AME titles and the table titles name the operator by the
  * same rule
  local effecttype Effects
  local Ceffecttype Effects
  if "`contreatelasticitytype'" == "dyex" local Ceffecttype Semi-elasticities (dyex)
  if "`poisson'" == "poisson" & "`contreat'" != "" & "`contreatelasticitytype'" == "dyex" local Ceffecttype Elasticities (dyex)

  * for histograms of i-level effects, we do the following:
  * ask for a margins estimation to give us treated cohort specific effects without SEs
  * stick them into a matrix
  * use the matrix to populate a dataset that we will use to make the histogram
  if "`histogramcohorteffects'" != "" {
    * the histogram diagnostic lives in wooldid_hist to keep the worker under Stata's
    * compiled-program size limit; the matrix name is minted here so it survives the call
    * and can be posted as e(histogramestimates) below
    tempname ___hist
    wooldid_hist , h(`___hist') iv(`_i') tv(`t') tf(`targetflag') ttrevar(`ttre') wtype(`weight') ifs(`ifstatement') dfr(`defaultframe') wa(`w_att') wai(`w_att_i') wait(`w_att_it') ct(`contreat') cet(`contreatelasticitytype') pm(`poismarginstext') pmc(`poismarginstextC') fcn(`fcnoes') sp(`saveplots') elbl(`effecttype') celbl(`Ceffecttype') `att' `att_it' `att_i' `att_itime' `verbose' `saveplotsrep'
  }




  ***************************************************************************************************
  *****************************         GATHER MAIN EFFECTS AND HORIZON EFFECTS       ****************************
  ******************************************************************************************
  * the text below ensures margins produces p-values using t-tests with same dof as reghdfe; default is a z test w/ dof = infinity
  local marginsdof df(`df_r')

  * fast (no-SE) mode - every margins call runs with nose, so margins skips the
  * delta-method VCE (the dominant cost of a margins call in wooldid's design). r(table)
  * then comes back with ONE row instead of nine, which is why every six-row slice below
  * is padded through `f9tab' first.
  if "`fastnose'" != "" local marginsdof nose
  * the subgroup-by-horizon margins call keeps its VCE even in fast mode: the estimability drop
  * reads margins' omission marker, which nose suppresses. without the carve-out a structural-
  * zero horizon is reported (and ranked by randinf()), and the observed and replication column
  * sets diverge. the b/V capture stays keyed on `marginsdof', so fast mode still posts no
  * e(V_es_*)
  local sgmarginsdof `marginsdof'
  if "`fastnose'" != "" & "`subgroups'" != "" & `espre' + `espl' > 0 local sgmarginsdof df(`df_r')
  * fast mode posts the event-study coefficient vector and e(numpre_*), as the help
  * documents, while e(V_es_*) stays withheld. the event-study capture sites below therefore capture b alone
  * wherever margins was asked for nose, and the posting block reads an empty f2v_ as "no
  * covariance to post". the observed run of a randinf() under a typed fastnose is carved out
  * here: its stored-result contract is the randomization-inference one, and its
  * replications are nested fastnose calls that consume e(b) alone. impvalues sets nose on
  * its own account below and is untouched (it is refused with fastnose in any case)
  local f2bonly = ("`fastnose'" != "" & "`randinf'" == "")
  tempname f9tab

  * do not calculate traditional SEs if producing Ibragimov and Muller style p-values
  if "`impvalues'" != "" {
    local marginsdof nose
    * --- IM (Ibragimov-Muller) degeneracy guard: shared tolerance + one-time caution flag ---
    * consumed by all six IM ttest sites. a collapsed cross-cluster spread (per-cluster estimates
    * numerically identical, e.g. noiseless/deterministic data) makes the IM SE not identified;
    * detect on the reported SE relative to the estimate (ttest returns r(se)/r(sd_1), NOT r(sd)),
    * strict relative only -- an absolute floor would false-fire on structural-zero estimands
    local imdegtol_rel = 1e-10
    * --- the IM reference distribution, for e(df_r) ---
    * every printed t, p and interval on this path comes from ttest, i.e. t(q-1) where q is the
    * number of clusters that contributed a non-missing per-cluster margin to that row, and q
    * varies row by row. The df that ereturn post's dof() carries is the stage-1 regression's
    * residual df, which is always larger, so ereturn display / lincom / test / esttab / coefplot
    * would report p-values too small and intervals too narrow against the table wooldid printed.
    * Each surviving IM row appends its r(df_t) here; the minimum is written over e(df_r) after
    * the post (conservative where the rows disagree). Posting it missing is not an option: the
    * normal fallback is anti-conservative against every row's t.
    local imdflist
    local imdegwarned
    local imdegmsg "Caution: impvalues failed and returned missing p-values for at least one estimate due to cluster-specific estimates all being identical, probably indicating an unidentified model or degenerate data."
  }

  * pretrendtest(): the covariance of the pre-treatment coefficients with each pooled estimate (wooldid_ptpcv)
  tempname ptpJ ptpCatt ptpCatt_it ptpCame ptpCame_it
  local ptpcv = ("`pretrendtest'" != "" & "`bootstrap'`wdrepmode'`fastnose'`impvalues'" == "")

  * loop through requested estimate types - basically just different weights
  foreach item in `att' `att_it' `att_i' `att_itime' {
    if "`verbose'" == "verbose" dis as text "{p 0 4 2}Wooldid is now computing `item' estimates for the full sample, including event study estimates.{p_end}"

    tempname ___`item'
    * use margins to produce the post treatment average effect within the treated group. captured via targetflag = 1 & t >= treatment period
    * do this for the non-impvalues case
    if "`impvalues'" == "" {
      qui margins [`weight'=`w_`item''] , dydx(`targetflag') subpop(if `ifstatement' & `targetflag'==1 & `t' >= `ttre') noestimcheck `poismarginstext' `marginsdof' `fcnoes'
      matrix `f9tab' = r(table)
      if rowsof(`f9tab') < 6 {
        matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
        matrix rownames `f9tab' = b se t pvalue ll ul
      }
      matrix `___`item'' = `f9tab'[1..6,2]'
      if `ptpcv' wooldid_ptpcv , m(j) j(`ptpJ') r(2)
    }
    * this block below produces IM p-values
    * basic principle: ignore normal SEs, get treatment effects per cluster. then, t-test the set of cluster-specific effects
    if "`impvalues'" == "impvalues" {
      qui margins [`weight'=`w_`item''] , dydx(`targetflag') subpop(if `ifstatement' & `targetflag'==1 & `t' >= `ttre') noestimcheck `poismarginstext' nose over(`cluster') `fcnoes'
      tempname ibmucoefs
      tempname ibmuframe
      * this column count / 2 object will appear frequently - it exists in the non-contreat margins commands b/c it is required to skip over a large slate of null estimates
      *     specifically, estimates for targetflag==0 have to be jumped over
      local matrixstartgrab = floor(`=colsof(r(b))'/2)+1
      matrix `ibmucoefs' =  r(b)[1, `matrixstartgrab'..`=colsof(r(b))']'
      frame create `ibmuframe'
      frame change `ibmuframe'
      qui svmat double `ibmucoefs'
      qui gstats sum `ibmucoefs'1, meanonly
      local b = r(mean)
      qui ttest `ibmucoefs'1 == 0
      local se = r(se)
      local imt = r(t)
      local imp = r(p)
      local im_ll = `b' + invt(r(df_t), (100 - `wdlvl')/200)*`se'
      local im_ul = `b' - invt(r(df_t), (100 - `wdlvl')/200)*`se'
      * record this row's IM reference df. Only rows that survive the degeneracy scrub
      * immediately below count - the predicate here is the exact negation of the scrub's,
      * so the two can never disagree - and a row with a single contributing cluster is
      * excluded by !missing(`se') (ttest leaves r(se) missing and r(df_t) = 0 there).
      * r(df_t) is still live: the line above just read it, and nothing between the ttest
      * and here is r-class.
      if !missing(`se') & `se' >= `imdegtol_rel'*abs(`b') local imdflist `imdflist' `=r(df_t)'
      if !missing(`se') & `se' < `imdegtol_rel'*abs(`b') {
        local se .
        local imt .
        local imp .
        local im_ll .
        local im_ul .
        if "`imdegwarned'" == "" {
          wooldid_lead dis as text "{p 0 4 2}`imdegmsg'{p_end}"
          local imdegwarned 1
        }
      }
      matrix `___`item'' = (`b',`se', `imt', `imp', `im_ll', `im_ul')
      frame change `defaultframe'
      frame drop `ibmuframe'
      matrix drop `ibmucoefs'
    }

    * average pre-treatment effect
    if (`espre' > 0 & "`esfixedbaseperiod'" == "") | ("`esfixedbaseperiod'" == "esfixedbaseperiod" & (`esrelativeto' < -1 | (`min_t' > 2 | (`min_t' > 1 & "`timetrends'" == "")))) {
      tempname ___`item'_pre

      if "`impvalues'" == "" {
        qui margins [`weight'=`w_`item''] , dydx(`targetflag') subpop(if `ifstatement' & `targetflag'==1 & `t' < `ttre' & `_t' != 0) noestimcheck `poismarginstext' `marginsdof' `fcnoes'
        matrix `f9tab' = r(table)
        if rowsof(`f9tab') < 6 {
          matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
          matrix rownames `f9tab' = b se t pvalue ll ul
        }
        matrix `___`item'_pre' = `f9tab'[1..6,2]'
      }

      * this produces an IM p-values
      if "`impvalues'" == "impvalues" {
        qui  margins [`weight'=`w_`item''] , dydx(`targetflag') subpop(if `ifstatement' & `targetflag'==1 & `t' < `ttre' & `_t' != 0) noestimcheck `poismarginstext' nose over(`cluster') `fcnoes'
        tempname ibmucoefs
        tempname ibmuframe
        local matrixstartgrab floor(`=colsof(r(b))'/2)+1
        matrix `ibmucoefs' =  r(b)[1, `matrixstartgrab'..`=colsof(r(b))']'
        frame create `ibmuframe'
        frame change `ibmuframe'
        qui svmat double `ibmucoefs'
        qui gstats sum `ibmucoefs'1, meanonly
        local b = r(mean)
        qui ttest `ibmucoefs'1 == 0
        local se = r(se)
        local imt = r(t)
        local imp = r(p)
        local im_ll = `b' + invt(r(df_t), (100 - `wdlvl')/200)*`se'
        local im_ul = `b' - invt(r(df_t), (100 - `wdlvl')/200)*`se'
        * this row's IM df for e(df_r); guard explained at the first IM site
        if !missing(`se') & `se' >= `imdegtol_rel'*abs(`b') local imdflist `imdflist' `=r(df_t)'
        if !missing(`se') & `se' < `imdegtol_rel'*abs(`b') {
          local se .
          local imt .
          local imp .
          local im_ll .
          local im_ul .
          if "`imdegwarned'" == "" {
            wooldid_lead dis as text "{p 0 4 2}`imdegmsg'{p_end}"
            local imdegwarned 1
          }
        }
        matrix `___`item'_pre' = (`b',`se', `imt', `imp', `im_ll', `im_ul')
        frame change `defaultframe'
        frame drop `ibmuframe'
        matrix drop `ibmucoefs'
      }
      local mainpre 1
    }

    * effect by horizons
    if `espre' + `espl' > 0   {
      * att_i and att_itime are not particularly valuable concepts to bring to a horizons estimate
      * the reason: each i will only present once in a given horizon anyway
      * so the only way to get estimates where each i has an equal representation at each horizon
      * is to use att_it, which is how I address this
      local horizitem att
      if "`item'" != "att" local horizitem att_it
      cap confirm  matrix `___`horizitem'_horiz'
      * this prevents estimating horizons if done already for a non att - relevant b/c some weight types will always yield the same horizon specific estimate
      if _rc != 0 {
        * the idea behind this margins statement is to use the information in horizonstarter and horizonend to figure out which relative periods are requested
        * and then calculate all relative period effects in that range
        tempname ___`horizitem'_horiz

        if "`impvalues'" == "" {
          qui margins [`weight'=`w_`horizitem''] , dydx(`targetflag') subpop(if `ifstatement' & `targetflag'==1 & `_t' >= `horizonstarter' & `_t' <= `horizonend' ) noestimcheck   over(`_t') `poismarginstext' `marginsdof' `fcnoes'
          local matrixstartgrab = floor(`=colsof(r(b))'/2)+1
          matrix `f9tab' = r(table)
          if rowsof(`f9tab') < 6 {
            matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
            matrix rownames `f9tab' = b se t pvalue ll ul
          }
          matrix `___`horizitem'_horiz' = ( `f9tab'[1..6, `matrixstartgrab'..`=colsof(r(b))']',`relyrcolumn')
          * capture event-study b/V (relyr-labeled) for honestdid/lincom/test
          if "`marginsdof'" != "nose" | `f2bonly' {
            tempname f2bmat f2vmat
            matrix `f2bmat' = r(b)[1, `matrixstartgrab'..`=colsof(r(b))']
            local f2k `horizitem'
            local f2b_`f2k' `f2bmat'
            * nose leaves margins no r(V) to slice, so f2v_ stays empty and this family
            * posts its coefficients without a covariance
            if "`marginsdof'" != "nose" {
              matrix `f2vmat' = r(V)[`matrixstartgrab'..`=colsof(r(b))', `matrixstartgrab'..`=colsof(r(b))']
              local f2v_`f2k' `f2vmat'
            }
            local f2keys `f2keys' `f2k'
            local f2rl_`f2k'
            forval f2ri = 1/`=rowsof(`relyrcolumn')' {
              local f2rv = `relyrcolumn'[`f2ri',1]
              if `f2rv' < 0  local f2rl_`f2k' `f2rl_`f2k'' pre`=abs(`f2rv')'
              else          local f2rl_`f2k' `f2rl_`f2k'' post`f2rv'
            }
          }
          if `ptpcv' wooldid_ptpcv , m(v) j(`ptpJ') r(`matrixstartgrab') c(`ptpC`horizitem'') l(`f2rl_`horizitem'') i(`item' `horizitem')
        }

        *constraints on margins setup requires looping through horizons for doing the impvalues approach. reason is you aren't allowed to do over (two sets of variables) without extra setup
        if "`impvalues'" == "impvalues" {
          local currenthoriz 1
          tempname horizhold
          foreach horizon in `horizlist' {
            qui  margins [`weight'=`w_`horizitem''] , dydx(`targetflag') subpop(if `ifstatement' & `_t' == `horizon' & `targetflag'==1  & `_t' != 0) noestimcheck `poismarginstext' nose over(`cluster') `fcnoes'
            tempname ibmucoefs
            tempname ibmuframe
            local matrixstartgrab floor(`=colsof(r(b))'/2)+1
            matrix `ibmucoefs' =  r(b)[1, `matrixstartgrab'..`=colsof(r(b))']'
            frame create `ibmuframe'
            frame change `ibmuframe'
            qui svmat double `ibmucoefs'
            qui gstats sum `ibmucoefs'1, meanonly
            local b = r(mean)
            qui ttest `ibmucoefs'1 == 0
            local se = r(se)
            local imt = r(t)
            local imp = r(p)
            local im_ll = `b' + invt(r(df_t), (100 - `wdlvl')/200)*`se'
            local im_ul = `b' - invt(r(df_t), (100 - `wdlvl')/200)*`se'
            * this row's IM df for e(df_r); guard explained at the first IM site
            if !missing(`se') & `se' >= `imdegtol_rel'*abs(`b') local imdflist `imdflist' `=r(df_t)'
            if !missing(`se') & `se' < `imdegtol_rel'*abs(`b') {
              local se .
              local imt .
              local imp .
              local im_ll .
              local im_ul .
              if "`imdegwarned'" == "" {
                wooldid_lead dis as text "{p 0 4 2}`imdegmsg'{p_end}"
                local imdegwarned 1
              }
            }
            if `currenthoriz' == 1 matrix `horizhold' = (`b',`se', `imt', `imp', `im_ll', `im_ul')
            if `currenthoriz' >1  matrix `horizhold' = `horizhold' \ (`b',`se', `imt', `imp', `im_ll', `im_ul')
            frame change `defaultframe'
            frame drop `ibmuframe'
            local ++currenthoriz
            matrix drop `ibmucoefs'
          }
          matrix `___`horizitem'_horiz' = ( `horizhold',`relyrcolumn')
        }
      }
    }
  }


  if "`verbose'" == "verbose" dis as text "{p 0 4 2}Wooldid has completed production of all main average treatment effects for the full sample.{p_end}"









  **********************************************************************************************************************************************
  *****************************         MAKE CONTINUOUS TREATMENT EFFECTS PLOTS AND CALCULATE CONTINUOUS TREATMENT EFFECTS      ****************************
  **********************************************************************************************************************************************
  * graph window management: graphs are created with name(..., replace) so a re-run overwrites wooldid's own prior graphs; the user's unrelated graphs are left in memory
  local cfxmatricestoreturn
  local cfxnp 0

  * continuous treatment estimates are constructed borderline identically to the main estimates until we get to cfx plots
  if "`contreat'" != "" {

    foreach item in `att' `att_it' `att_i' `att_itime' {
      if "`verbose'" == "verbose" dis as text "{p 0 4 2}Wooldid is now working on `item'-weighted average marginal effect estimation and production of any requested continuous treatment effects plots, including plots by subgroup.{p_end}"
      tempname ___C`item'
      * posttreatment average marginal effect of the continuous treatment variable generated here - just a matter of specifying contreat vs targetflag to get an AME of some sort
      * no skip-half-the-matrix adjustment is needed here: with a continuous variable, estimates are not computed at 0 and 1
      if "`impvalues'" == "" {
        qui margins [`weight'=`w_`item''] , `contreatelasticitytype'(`contreat') subpop(if `ifstatement' & `targetflag'==1 & `t' >= `ttre') noestimcheck `poismarginstextC' `marginsdof' `fcnoes'
        matrix `f9tab' = r(table)
        if rowsof(`f9tab') < 6 {
          matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
          matrix rownames `f9tab' = b se t pvalue ll ul
        }
        matrix `___C`item'' = `f9tab'[1..6,1]'
        * AMESE: under cell containment the CRVE ame variance is not the ame's
        if `amescrub' {
          forval amej = `amescrublo'/6 {
            matrix `___C`item''[1, `amej'] = .
          }
        }
        if `ptpcv' wooldid_ptpcv , m(j) j(`ptpJ') r(1)
      }

      if "`impvalues'" == "impvalues" {
        qui margins [`weight'=`w_`item''] , `contreatelasticitytype'(`contreat') subpop(if `ifstatement' & `targetflag'==1 & `t' >= `ttre') noestimcheck `poismarginstextC' nose over(`cluster') `fcnoes'
        tempname ibmucoefs
        tempname ibmuframe
        matrix `ibmucoefs' =  r(b)[1, 1..`=colsof(r(b))']'
        frame create `ibmuframe'
        frame change `ibmuframe'
        qui svmat double `ibmucoefs'
        qui gstats sum `ibmucoefs'1, meanonly
        local b = r(mean)
        qui ttest `ibmucoefs'1 == 0
        local se = r(se)
        local imt = r(t)
        local imp = r(p)
        local im_ll = `b' + invt(r(df_t), (100 - `wdlvl')/200)*`se'
        local im_ul = `b' - invt(r(df_t), (100 - `wdlvl')/200)*`se'
        * this row's IM df for e(df_r); guard explained at the first IM site
        if !missing(`se') & `se' >= `imdegtol_rel'*abs(`b') local imdflist `imdflist' `=r(df_t)'
        if !missing(`se') & `se' < `imdegtol_rel'*abs(`b') {
          local se .
          local imt .
          local imp .
          local im_ll .
          local im_ul .
          if "`imdegwarned'" == "" {
            wooldid_lead dis as text "{p 0 4 2}`imdegmsg'{p_end}"
            local imdegwarned 1
          }
        }
        matrix `___C`item'' = (`b',`se', `imt', `imp', `im_ll', `im_ul')
        frame change `defaultframe'
        frame drop `ibmuframe'
        matrix drop `ibmucoefs'
      }

      * pretreatment average marginal effect of the continuous treatment variable
      if (`espre' > 0 & "`esfixedbaseperiod'" == "") | ("`esfixedbaseperiod'" == "esfixedbaseperiod" & (`esrelativeto' < -1 | (`min_t' > 2 | (`min_t' > 1 & "`timetrends'" == "")))) {
        tempname ___C`item'_pre

        if "`impvalues'" == "" {
          qui margins [`weight'=`w_`item''] , `contreatelasticitytype'(`contreat') subpop(if `ifstatement' & `targetflag'==1 & `t' < `ttre' & `_t' != 0) noestimcheck `poismarginstextC' `marginsdof' `fcnoes'
          matrix `f9tab' = r(table)
          if rowsof(`f9tab') < 6 {
            matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
            matrix rownames `f9tab' = b se t pvalue ll ul
          }
          matrix `___C`item'_pre' = `f9tab'[1..6,1]'
          * AMESE scrub (see the main-ame twin)
          if `amescrub' {
            forval amej = `amescrublo'/6 {
              matrix `___C`item'_pre'[1, `amej'] = .
            }
          }
        }

        if "`impvalues'" == "impvalues" {
          qui margins [`weight'=`w_`item''] , `contreatelasticitytype'(`contreat') subpop(if `ifstatement' & `targetflag'==1 & `t' < `ttre' & `_t' != 0) noestimcheck `poismarginstextC' nose over(`cluster') `fcnoes'
          tempname ibmucoefs
          tempname ibmuframe
          matrix `ibmucoefs' =  r(b)[1, 1..`=colsof(r(b))']'
          frame create `ibmuframe'
          frame change `ibmuframe'
          qui svmat double `ibmucoefs'
          qui gstats sum `ibmucoefs'1, meanonly
          local b = r(mean)
          qui ttest `ibmucoefs'1 == 0
          local se = r(se)
          local imt = r(t)
          local imp = r(p)
          local im_ll = `b' + invt(r(df_t), (100 - `wdlvl')/200)*`se'
          local im_ul = `b' - invt(r(df_t), (100 - `wdlvl')/200)*`se'
          * this row's IM df for e(df_r); guard explained at the first IM site
          if !missing(`se') & `se' >= `imdegtol_rel'*abs(`b') local imdflist `imdflist' `=r(df_t)'
          if !missing(`se') & `se' < `imdegtol_rel'*abs(`b') {
            local se .
            local imt .
            local imp .
            local im_ll .
            local im_ul .
            if "`imdegwarned'" == "" {
              wooldid_lead dis as text "{p 0 4 2}`imdegmsg'{p_end}"
              local imdegwarned 1
            }
          }
          matrix `___C`item'_pre' = (`b',`se', `imt', `imp', `im_ll', `im_ul')
          frame change `defaultframe'
          frame drop `ibmuframe'
          matrix drop `ibmucoefs'
        }
      }



      ************** MAKE CFX PLOTS - effects of treatment (ATT type and AME type) across the contreat distribution (across the lattice)
      if "`makecfxplots'" != "" & ("`item'" == "att" | "`safety'" == "off") {

        local cfxmatendpoint 6
        * the randinf() carve-out below applies to cfxplotnose too, and so does bootstrap().
        * Truncating unconditionally would leave every cfx matrix one column wide under either
        * engine, and wooldid_ricellsx / wooldid_bootcellsx would skip all of them on their
        * six-column test, and the cells would keep their point estimates and nothing else,
        * silently. The 6-column shape is missing-padded here (r(table) is short under nose and
        * the padding below fills it), which is exactly what the cell rewiring needs to fill
        * se/p/ll/ul from the replications. The replications themselves still run nose and
        * return one column: the harvest reads only their point estimates. ritstat, which
        * needs the cells' standard errors, drops cfxplotnose in wooldid_validate instead
        if "`cfxplotnose'" != "" & "`randinf'`bootstrap'" == "" local cfxmatendpoint 1
        * fast mode keeps the cfx matrices in the 1-column (point estimates only) shape that
        * cfxplotnose produces, rather than minting a 6-column-with-missings shape.
        * under randinf() the 6-column shape is kept (missing-padded) so the shell's cell
        * rewiring can fill p/ll/ul from the replications - the same carve-out cfxplotnose
        * takes above
        if "`fastnose'" != "" & "`randinf'" == "" local cfxmatendpoint 1
        * build the margins se/df option in a per-iteration copy rather than overwriting the user's
        * cfxplotnose flag: the overwrite leaked across the estimand loop, so every estimand after
        * the first was treated as if cfxplotnose had been specified, silently truncating its
        * returned cfx matrices to the estimate row only
        local cfxseopt `marginsdof'
        if "`cfxplotnose'" == "cfxplotnose" local cfxseopt nose

        * specify title for cfx plots x axis
        if "`cfxlattice'" != ""   local cfx_xtitle xtitle("estimation lattice: `cfxlattice'")
        if "`cfxlattice'" == "" & wordcount("`lattice'")==2 {
          local cfx_xtitle xtitle("`latticenum' quantiles (type: `latticetype')")
        }

        * use the lattice var for the plots if cfxlattice is not specified; a per-iteration copy
        * keeps the user's cfxlattice local pristine, so later iterations' x-axis titles do not
        * pick up the auto-lattice tempvar's internal name
        local cfxlatticeplot `cfxlattice'
        if "`cfxlatticeplot'" == "" local cfxlatticeplot `latticevar'

        * loop through plot types to make
        * note that we never apply impvalues here - except in rare cases, it probably (even more severely than normal) violates IM assumptions to do this at specific lattice points like this
        local cfxplotcaselist
        if `cfxpost' == 1 local cfxplotcaselist cfxpost
        if `cfxpre' == 1 local cfxplotcaselist `cfxplotcaselist'  cfxpre
        foreach cfxplotcase in `cfxplotcaselist'  `cfxrelyrlist' {
          local cfxif
          local nametext `cfxplotcase'
          if "`cfxplotcase'" == "cfxpost" & `cfxpost' ==1 {
            local cfxif & `t' >= `ttre' & `ttre' != .
            local titletext "Post-treatment `effecttype' Across the `contreat' distribution"
          }
          if "`cfxplotcase'" == "cfxpre" & `cfxpre' ==1 {
            local cfxif & `t' < `ttre' & `ttre' != .
            local titletext "Pre-treatment `effecttype' Across the `contreat' distribution"
          }
          if "`cfxplotcase'" != "cfxpre" & "`cfxplotcase'" != "cfxpost" {
            local cfxif & `_t' - `min_t' - 1 == `cfxplotcase' & `ttre' != .
            local nametext = "relyr" + subinstr("`cfxplotcase'","-","n",.)
            local titletext "`effecttype' Across the `contreat' distribution at Relative Time `cfxplotcase'"
          }

          if "`item'" == "att" local ytext "ATT on `y'"
          if "`item'" == "att_it" local ytext "ATT_it on `y'"
          if "`item'" == "att_itime" local ytext "ATT_itime on `y'"
          if "`item'" == "att_i" local ytext "ATT_i on `y'"

          * conceptually, all we are doing is asking for treatment effects to be generated using over(cfxlattice) - but this tends to be a pretty taxing request, actually
          * we then ask margins plot to handle plot production for us here
          qui margins [`weight'=`w_`item''] , dydx(`targetflag') subpop(if `ifstatement' & `targetflag'==1  `cfxif') noestimcheck over(`cfxlatticeplot') `cfxseopt' `poismarginstext' `fcnoes'
          tempname cfx`item'_`nametext'
          matrix `f9tab' = r(table)
          if rowsof(`f9tab') < 6 {
            matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
            matrix rownames `f9tab' = b se t pvalue ll ul
          }
          matrix `cfx`item'_`nametext'' = `f9tab'[1..`cfxmatendpoint',floor(`=colsof(r(table))'/2)+1..`=colsof(r(table))']'
          * under bootstrap() the plot is drawn by wooldid_cfxplots from the rewired matrix
          * after the bootstrap, so neither the analytic plot nor its file is produced here;
          * the title and y-title it needs are kept per matrix. a one-row matrix is a plot that
          * realizes a single lattice level, which gets no figure (the rule of wooldid_cfxfig)
          if "`wdrepmode'" == "" & "`bootstrap'`randinf'" == "" & rowsof(`cfx`item'_`nametext'') > 1 {
            qui marginsplot, recastci(rarea) plotopts(color(navy)) ciopts(color(navy%50)) `cfx_xtitle'  scale(.85) ytitle("`ytext'") title("`titletext'") name("cfx`item'_`nametext'", replace)
          }
          if "`saveplots'" != "" & "`wdrepmode'" == "" & "`bootstrap'`randinf'" == "" & rowsof(`cfx`item'_`nametext'') > 1 qui graph save "`saveplots'_cfx`item'_`nametext'.gph", `saveplotsrep'
          local cfxatt_ttl `"`titletext'"'
          local cfxatt_ytx `"`ytext'"'
          local cfxxt_meta `"`cfx_xtitle'"'

          * this code here just handles text to switch to contreat
          if "`item'" == "att" local ytext "AME on `y'"
          if "`item'" == "att_it" local ytext "AME_it on `y'"
          if "`item'" == "att_itime" local ytext "AME_itime on `y'"
          if "`item'" == "att_i" local ytext "AME_i on `y'"

          if "`cfxplotcase'" == "cfxpost" & `cfxpost' ==1 {
            local titletext "Post-treatment `Ceffecttype' Across the `contreat' distribution"
          }
          if "`cfxplotcase'" == "cfxpre" & `cfxpre' ==1 {
            local titletext "Pre-treatment `Ceffecttype' Across the `contreat' distribution"
          }
          if "`cfxplotcase'" != "cfxpre" & "`cfxplotcase'" != "cfxpost" {
            local titletext "`Ceffecttype' Across the `contreat' distribution at Relative Time `cfxplotcase'"
          }

          * proceed for continuous treatment
          local itemtext = subinstr("`item'","att","ame",.)
          qui margins [`weight'=`w_`item''] , `contreatelasticitytype'(`contreat') subpop(if `ifstatement' & `targetflag'==1  `cfxif') noestimcheck over(`cfxlatticeplot') `cfxseopt' `poismarginstextC' `fcnoes'
          tempname cfx`itemtext'_`nametext'
          matrix `f9tab' = r(table)
          if rowsof(`f9tab') < 6 {
            matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
            matrix rownames `f9tab' = b se t pvalue ll ul
          }
          matrix `cfx`itemtext'_`nametext'' = `f9tab'[1..`cfxmatendpoint',1..`=colsof(r(table))']'
          * AMESE: the ame cfx inference columns come from the same refused CRVE
          if `amescrub' & `cfxmatendpoint' > 1 {
            forval amer = 1/`=rowsof(`cfx`itemtext'_`nametext'')' {
              forval amej = `amescrublo'/`cfxmatendpoint' {
                matrix `cfx`itemtext'_`nametext''[`amer', `amej'] = .
              }
            }
          }
          wooldid_cfxone `cfx`item'_`nametext'' `cfx`itemtext'_`nametext'' if `ifstatement' & `targetflag'==1 `cfxif', lat(`cfxlatticeplot') w(`w_`item'') `fcnoes' gph(`=cond("`saveplots'" != "" & "`saveplotsrep'`wdrepmode'`bootstrap'`randinf'" == "", "`saveplots'_cfx`itemtext'_`nametext'.gph", "")')
          local amecfxci recastci(rarea) ciopts(color(navy%50))
          if `amescrub' local amecfxci noci
          if "`wdrepmode'" == "" & "`bootstrap'`randinf'" == "" & !`wdcfxvoid' {
            qui marginsplot, `amecfxci' plotopts(color(navy)) `cfx_xtitle' ytitle("`ytext'")  scale(.85) title("`titletext'") name("cfx`itemtext'_`nametext'", replace)
          }
          if "`saveplots'" != "" & "`wdrepmode'" == "" & "`bootstrap'`randinf'" == "" & !`wdcfxvoid' qui graph save "`saveplots'_cfx`itemtext'_`nametext'.gph", `saveplotsrep'
          local cfxmatricestoreturn `cfxmatricestoreturn' cfx`itemtext'_`nametext' cfx`item'_`nametext'
          * plot metadata by position in cfxmatricestoreturn (ame first, then att)
          local ++cfxnp
          local cfxttl`cfxnp' `"`titletext'"'
          local cfxytx`cfxnp' `"`ytext'"'
          local ++cfxnp
          local cfxttl`cfxnp' `"`cfxatt_ttl'"'
          local cfxytx`cfxnp' `"`cfxatt_ytx'"'
        }

        *********** MAKE CFX PLOTS BY SG (by looping through sgs)
        if "`makecfxplotsbysg'" == "makecfxplotsbysg" {
          foreach sgcase in `sglist' {
            local cfxplotcaselist
            if `cfxpost' == 1 local cfxplotcaselist cfxpost
            if `cfxpre' == 1 local cfxplotcaselist `cfxplotcaselist'  cfxpre
            foreach cfxplotcase in `cfxplotcaselist'  `cfxrelyrlist' {
              local cfxif
              local nametext `cfxplotcase'
              if "`cfxplotcase'" == "cfxpost" & `cfxpost' ==1 {
                local cfxif & `t' >= `ttre' & `ttre' != .
                local titletext "Post-treatment `effecttype' Across the `contreat' distribution for `subgroups' = `sgcase'"
              }
              if "`cfxplotcase'" == "cfxpre" & `cfxpre' ==1 {
                local cfxif & `t' < `ttre' & `ttre' != .
                local titletext "Pre-treatment `effecttype' Across the `contreat' distribution for `subgroups' = `sgcase'"
              }
              if "`cfxplotcase'" != "cfxpre" & "`cfxplotcase'" != "cfxpost" {
                local cfxif & `_t' - `min_t' - 1 == `cfxplotcase' & `ttre' != .
                local nametext = "relyr" + subinstr("`cfxplotcase'","-","n",.)
                local titletext "`effecttype' Across the `contreat' distribution at Relative Time `cfxplotcase' for `subgroups' = `sgcase'"
              }
              if "`item'" == "att" local ytext "ATT on `y'"
              if "`item'" == "att_it" local ytext "ATT_it on `y'"
              if "`item'" == "att_itime" local ytext "ATT_itime on `y'"
              if "`item'" == "att_i" local ytext "ATT_i on `y'"

              qui margins [`weight'=`w_`item''] , dydx(`targetflag') subpop(if `ifstatement' & `subgroups' == `sgcase' & `targetflag'==1  `cfxif') noestimcheck over(`cfxlatticeplot') `cfxseopt' `poismarginstext' `fcnoes'
              tempname cfx`item'_`nametext'_sg`sgcase'
              matrix `f9tab' = r(table)
              if rowsof(`f9tab') < 6 {
                matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
                matrix rownames `f9tab' = b se t pvalue ll ul
              }
              matrix `cfx`item'_`nametext'_sg`sgcase''  = `f9tab'[1..`cfxmatendpoint',floor(`=colsof(r(b))'/2)+1..`=colsof(r(b))']'
              if "`wdrepmode'" == "" & "`bootstrap'`randinf'" == "" & rowsof(`cfx`item'_`nametext'_sg`sgcase'') > 1 {
                qui marginsplot, recastci(rarea) plotopts(color(navy)) ciopts(color(navy%50)) `cfx_xtitle' ytitle("`ytext'") title("`titletext'") scale(.85) name("cfx`item'_`nametext'_sg`sgcase'", replace)
              }
              if "`saveplots'" != "" & "`wdrepmode'" == "" & "`bootstrap'`randinf'" == "" & rowsof(`cfx`item'_`nametext'_sg`sgcase'') > 1 qui graph save "`saveplots'_cfx`item'_`nametext'_sg`sgcase'.gph", `saveplotsrep'
              local cfxatt_ttl `"`titletext'"'
              local cfxatt_ytx `"`ytext'"'
              if "`item'" == "att" local ytext "AME on `y'"
              if "`item'" == "att_it" local ytext "AME_it on `y'"
              if "`item'" == "att_itime" local ytext "AME_itime on `y'"
              if "`item'" == "att_i" local ytext "AME_i on `y'"

              if "`cfxplotcase'" == "cfxpost" & `cfxpost' ==1 {
                local titletext "Post-treatment `Ceffecttype' Across the `contreat' distribution for `subgroups' = `sgcase'"
              }
              if "`cfxplotcase'" == "cfxpre" & `cfxpre' ==1 {
                local titletext "Pre-treatment `Ceffecttype' Across the `contreat' distribution for `subgroups' = `sgcase'"
              }
              if "`cfxplotcase'" != "cfxpre" & "`cfxplotcase'" != "cfxpost" {
                local titletext "`Ceffecttype' Across the `contreat' distribution at Relative Time `cfxplotcase' for `subgroups' = `sgcase'"
              }

              local itemtext = subinstr("`item'","att","ame",.)
              qui margins [`weight'=`w_`item''] , `contreatelasticitytype'(`contreat') subpop(if `ifstatement' & `subgroups' == `sgcase' & `targetflag'==1  `cfxif') noestimcheck over(`cfxlatticeplot') `cfxseopt' `poismarginstextC' `fcnoes'
              tempname cfx`itemtext'_`nametext'_sg`sgcase'
              matrix `f9tab' = r(table)
              if rowsof(`f9tab') < 6 {
                matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
                matrix rownames `f9tab' = b se t pvalue ll ul
              }
              matrix `cfx`itemtext'_`nametext'_sg`sgcase'' = `f9tab'[1..`cfxmatendpoint',1..`=colsof(r(b))']'
              * AMESE scrub (see the main cfx ame twin)
              if `amescrub' & `cfxmatendpoint' > 1 {
                forval amer = 1/`=rowsof(`cfx`itemtext'_`nametext'_sg`sgcase'')' {
                  forval amej = `amescrublo'/`cfxmatendpoint' {
                    matrix `cfx`itemtext'_`nametext'_sg`sgcase''[`amer', `amej'] = .
                  }
                }
              }
              wooldid_cfxone `cfx`item'_`nametext'_sg`sgcase'' `cfx`itemtext'_`nametext'_sg`sgcase'' if `ifstatement' & `subgroups' == `sgcase' & `targetflag'==1 `cfxif', lat(`cfxlatticeplot') w(`w_`item'') `fcnoes' gph(`=cond("`saveplots'" != "" & "`saveplotsrep'`wdrepmode'`bootstrap'`randinf'" == "", "`saveplots'_cfx`itemtext'_`nametext'_sg`sgcase'.gph", "")')
              local amecfxci recastci(rarea) ciopts(color(navy%50))
              if `amescrub' local amecfxci noci
              if "`wdrepmode'" == "" & "`bootstrap'`randinf'" == "" & !`wdcfxvoid' {
                qui marginsplot, plotopts(color(navy)) `amecfxci' `cfx_xtitle' ytitle("`ytext'") title("`titletext'")  scale(.85) name("cfx`itemtext'_`nametext'_sg`sgcase'", replace)
              }
              if "`saveplots'" != "" & "`wdrepmode'" == "" & "`bootstrap'`randinf'" == "" & !`wdcfxvoid' qui graph save "`saveplots'_cfx`itemtext'_`nametext'_sg`sgcase'.gph", `saveplotsrep'
              local cfxmatricestoreturn `cfxmatricestoreturn'   cfx`itemtext'_`nametext'_sg`sgcase' cfx`item'_`nametext'_sg`sgcase'
              local ++cfxnp
              local cfxttl`cfxnp' `"`titletext'"'
              local cfxytx`cfxnp' `"`ytext'"'
              local ++cfxnp
              local cfxttl`cfxnp' `"`cfxatt_ttl'"'
              local cfxytx`cfxnp' `"`cfxatt_ytx'"'
            }
          }
        }
      }


      ********** average marginal effects by horizon  horizons
      if `espre' + `espl' > 0  {
        local horizitem att
        if "`item'" != "att" local horizitem att_it
        cap confirm  matrix `___C`horizitem'_horiz'
        * this prevents estimating horizons if done already for a non att
        if _rc != 0 {
          tempname ___C`horizitem'_horiz

          if "`impvalues'" == "" {
            qui  margins [`weight'=`w_`horizitem''] , `contreatelasticitytype'(`contreat') subpop(if `ifstatement' & `targetflag'==1  & `_t' >= `horizonstarter' & `_t' <= `horizonend' ) noestimcheck   over(`_t') `poismarginstextC' `marginsdof' `fcnoes'
            matrix `f9tab' = r(table)
            if rowsof(`f9tab') < 6 {
              matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
              matrix rownames `f9tab' = b se t pvalue ll ul
            }
            matrix `___C`horizitem'_horiz' = (`f9tab'[1..6, 1..`=colsof(r(b))']',`relyrcolumn')
            * AMESE scrub: null the se/t/p/ci columns of every ame ES horizon
            if `amescrub' {
              forval amer = 1/`=rowsof(`___C`horizitem'_horiz')' {
                forval amej = `amescrublo'/6 {
                  matrix `___C`horizitem'_horiz'[`amer', `amej'] = .
                }
              }
            }
            * capture event-study b/V (relyr-labeled) for honestdid/lincom/test
            if "`marginsdof'" != "nose" | `f2bonly' {
              tempname f2bmat f2vmat
              matrix `f2bmat' = r(b)[1, 1..`=colsof(r(b))']
              local f2k = cond("`horizitem'"=="att","ame","ame_it")
              local f2b_`f2k' `f2bmat'
              if "`marginsdof'" != "nose" {
                matrix `f2vmat' = r(V)[1..`=colsof(r(b))', 1..`=colsof(r(b))']
                local f2v_`f2k' `f2vmat'
              }
              local f2keys `f2keys' `f2k'
              local f2rl_`f2k'
              forval f2ri = 1/`=rowsof(`relyrcolumn')' {
                local f2rv = `relyrcolumn'[`f2ri',1]
                if `f2rv' < 0  local f2rl_`f2k' `f2rl_`f2k'' pre`=abs(`f2rv')'
                else          local f2rl_`f2k' `f2rl_`f2k'' post`f2rv'
              }
            }
            if `ptpcv' wooldid_ptpcv , m(v) j(`ptpJ') r(1) c(`ptpC`f2k'') l(`f2rl_`f2k'') i(`item' `horizitem')
          }

          *constraints on margins setup requires looping through horizons
          if "`impvalues'" == "impvalues" {
            local currenthoriz 1
            tempname horizhold
            foreach horizon in `horizlist' {
              qui margins [`weight'=`w_`horizitem''] , `contreatelasticitytype'(`contreat') subpop(if `ifstatement' & `_t' == `horizon' & `targetflag'==1  ) noestimcheck   over(`cluster') `poismarginstextC' nose `fcnoes'
              tempname ibmucoefs
              tempname ibmuframe
              matrix `ibmucoefs' =  r(b)[1, 1..`=colsof(r(b))']'
              frame create `ibmuframe'
              frame change `ibmuframe'
              qui svmat double `ibmucoefs'
              qui gstats sum `ibmucoefs'1, meanonly
              local b = r(mean)
              qui ttest `ibmucoefs'1 == 0
              local se = r(se)
              local imt = r(t)
              local imp = r(p)
              local im_ll = `b' + invt(r(df_t), (100 - `wdlvl')/200)*`se'
              local im_ul = `b' - invt(r(df_t), (100 - `wdlvl')/200)*`se'
              * this row's IM df for e(df_r); guard explained at the first IM site
              if !missing(`se') & `se' >= `imdegtol_rel'*abs(`b') local imdflist `imdflist' `=r(df_t)'
              if !missing(`se') & `se' < `imdegtol_rel'*abs(`b') {
                local se .
                local imt .
                local imp .
                local im_ll .
                local im_ul .
                if "`imdegwarned'" == "" {
                  wooldid_lead dis as text "{p 0 4 2}`imdegmsg'{p_end}"
                  local imdegwarned 1
                }
              }
              if `currenthoriz' == 1 matrix `horizhold' = (`b',`se', `imt', `imp', `im_ll', `im_ul')
              if `currenthoriz' >1  matrix `horizhold' = `horizhold' \ (`b',`se', `imt', `imp', `im_ll', `im_ul')
              frame change `defaultframe'
              frame drop `ibmuframe'
              local ++currenthoriz
              matrix drop `ibmucoefs'
            }
            matrix `___C`horizitem'_horiz' = ( `horizhold',`relyrcolumn')
          }
        }
      }

    }
  }
  if "`verbose'" == "verbose" & "`contreat'" != "" dis as text "{p 0 4 2}Wooldid has finished production of average continuous treatment effects plots and all full treatment sample average marginal effects.{p_end}"








  ***************************************************************************************************
  *****************************         MAKE MAIN RESULTS BY SG  ***********************************
  ***************************************************************************************************

  **************** repeat the production of main results by sg
  local sgpre
  if "`subgroups'" != "" {
    if "`verbose'" == "verbose" dis as text "{p 0 4 2}Wooldid is now producing the final set of required margins calculations - those specific to particular subgroups.{p_end}"

      foreach item in `att' `att_it' `att_i' `att_itime' {
        * posttreatment effect - same production method as before, but with an over(sg)  component
        tempname ___`item'_s
        if "`impvalues'" == "" {
          * with more than one realized subgroup the sg-comparison pass below
          * issues this identical over(`subgroups') margins with pwcompare(effects)
          * bolted on, and Stata returns the subgroup LEVEL margins in r(table) beside
          * the pairwise rows in r(table_vs). defer the extraction to that pass rather
          * than paying for a second identical margins here. with a single realized
          * subgroup the comparison pass does not run at all, so the call stays.
          if wordcount("`sglist'") > 1 local sgeff3_`item' 1
          else {
            * this dedicated call writes the same displayed cells the screened pwcompare pass writes when
            * more than one subgroup is realized, so it takes the same F-collapse screen (see
            * wooldid_fcdeg). `levels' is right here - nothing contrasts these rows, since the
            * pairwise and joint subgroup machinery lives on the pwcompare pass, which does not run
            * at one realized subgroup - so at n = 1 the predicate reduces to the omission marker and
            * a missing / non-positive level variance.
            qui margins [`weight'=`w_`item''] , dydx(`targetflag') subpop(if `ifstatement' & `targetflag'==1 & `t' >= `ttre') noestimcheck over(`subgroups') `poismarginstext' `marginsdof' `fcnoes'
            if `fcsg' wooldid_fcdeg , levels
            local matrixstartgrab floor(`=colsof(r(b))'/2)+1
            matrix `f9tab' = r(table)
            if rowsof(`f9tab') < 6 {
              matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
              matrix rownames `f9tab' = b se t pvalue ll ul
            }
            matrix `___`item'_s' = `f9tab'[1..6,`matrixstartgrab'..`=colsof(r(b))']'
          }
        }


        * pretreatment effects
        if (`espre' > 0 & "`esfixedbaseperiod'" == "") | ("`esfixedbaseperiod'" == "esfixedbaseperiod" & (`esrelativeto' < -1 | (`min_t' > 2 | (`min_t' > 1 & "`timetrends'" == "")))) {
          tempname ___`item'_pre_s
          local sgpre 1
          * the subgroups the pre-period subpopulation actually realizes. when it realizes exactly
          * one, margins drops the over() stripe altogether and names the single row for the
          * targetflag tempvar (1.__000005), so no returned name carries the subgroup token and the
          * name match below cannot say which subgroup the row is. the rescue below must therefore
          * key on this pre-period count, not on wordcount(`sglist'), which is the post-period count
          * and a different quantity.
          * domain = the subpop of the level call that produces the collapsed stripe (the pwcompare
          * twin adds & `ttre' != ., a subset, so this list is a superset of what either call can
          * realize and the rescue errs toward NOT firing). computed over the data rather than
          * e(sample) for the same reason. glevelsof is rclass: this site is chosen because the
          * posttreatment r() above has already been read into ___`item'_s (or deferred to a later
          * pass that re-issues its own margins), and nothing between here and the pre-period
          * margins call reads r()
          if "`sgprelistdone'" == "" {
            local sgprelist
            cap qui glevelsof(`subgroups') if `ifstatement' & `targetflag'==1 & `t' < `ttre' & `_t' != 0 , clean local(sgprelist)
            if _rc != 0 local sgprelist
            local sgprelistdone 1
          }

          if "`impvalues'" == "" {
            * see the posttreatment twin. the pre-period comparison pass is
            * capture-wrapped (pwcompare hard-errors when the pre-period subpopulation
            * realizes a single subgroup), so its failure branch runs this call as a
            * fallback - the deferral must never be able to lose the level margins.
            if wordcount("`sglist'") > 1 local sgeff3pre_`item' 1
            else {
              * screened like the posttreatment twin above. `levels' additionally keeps the
              * contrast test off a pre-period subpopulation that can realize more than one
              * subgroup even where `sglist' (glevelsof on t >= ttre) holds one word - an
              * unbalanced panel whose pre-period units have no post rows - and nothing
              * contrasts these level rows either way.
              qui margins [`weight'=`w_`item''] , dydx(`targetflag') subpop(if `ifstatement' & `targetflag'==1 & `t' < `ttre' & `_t' != 0) noestimcheck over(`subgroups') `poismarginstext' `marginsdof' `fcnoes'
              if `fcsg' wooldid_fcdeg , levels
              local matrixstartgrab floor(`=colsof(r(b))'/2)+1
              matrix `f9tab' = r(table)
              if rowsof(`f9tab') < 6 {
                matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
                matrix rownames `f9tab' = b se t pvalue ll ul
              }
              matrix `___`item'_pre_s' = `f9tab'[1..6,`matrixstartgrab'..`=colsof(r(b))']'
            }
          }

        }

        * effects by horizon for sgs
        if `espre' + `espl' > 0 {
          foreach sgcase in `sglist' {
            local horizitem att
            if "`item'" != "att" local horizitem att_it
            cap confirm  matrix `___`horizitem'_horiz_s`sgcase''
            * this prevents estimating horizons if done already for a non att. a subgroup whose
            * event study is skipped entirely (below) leaves no matrix, so the skip is recorded
            * beside it: without the record every later estimand sharing this horizitem re-ran
            * the margins call and printed both cautions again
            if _rc != 0 & "`wdsgskip_`horizitem'_s`sgcase''" == "" {
              * re: estimability by sg. given each sg is composed of cohorts, if the sg exists in sample, then
              *     then this margins should be estimable since we would have seen the sg's cohorts dropped earlier
              *     if there was no post period or an insufficient pre-period
              * problem: this doesn't guarantee we see the same relative periods, however
              * the per-estimand relyr list starts empty so a subgroup whose event study is
              * skipped entirely (below) names no ES rows for this estimand
              local relyrlist_s`sgcase'_`horizitem'
              * F-collapse screen (see wooldid_fcdeg)
              qui margins [`weight'=`w_`horizitem''] , dydx(`targetflag') subpop(if `ifstatement' & `targetflag'==1  & `_t' >= `horizonstarter' & `_t' <= `horizonend' & `subgroups' == `sgcase' ) noestimcheck   over(`_t') `poismarginstext' `sgmarginsdof' `fcnoes'
              if `fcsg' wooldid_fcdeg , levels
              local matrixstartgrab = floor(`=colsof(r(b))'/2)+1
              tempname ___`horizitem'_horiz_s`sgcase'
              matrix `f9tab' = r(table)
              if rowsof(`f9tab') < 6 {
                matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
                matrix rownames `f9tab' = b se t pvalue ll ul
              }
              * capture event-study b/V (relyr-labeled) for honestdid/lincom/test
              if "`marginsdof'" != "nose" | `f2bonly' {
                tempname f2bmat f2vmat
                matrix `f2bmat' = r(b)[1, `matrixstartgrab'..`=colsof(r(b))']
                local f2k `horizitem'_s`sgcase'
                local f2b_`f2k' `f2bmat'
                * sgmarginsdof keeps this one call's VCE in fast mode, for the estimability
                * markers, so r(V) exists here where it does not elsewhere; the grab stays
                * keyed on `marginsdof' so fast mode still posts none
                if "`marginsdof'" != "nose" {
                  matrix `f2vmat' = r(V)[`matrixstartgrab'..`=colsof(r(b))', `matrixstartgrab'..`=colsof(r(b))']
                  local f2v_`f2k' `f2vmat'
                }
                local f2keys `f2keys' `f2k'
              }
              *the above will be updated w/ rownames / relyrs by the below

              * SGs need not have the same number of relative periods appear for each
              * this code block below figures out what relative periods appear for them
              tempname nameget relyrcolumn_s`sgcase'
              matrix `nameget' = r(table)[1, `matrixstartgrab'..`=colsof(r(b))']
              local names: colnames `nameget'
              matrix drop `nameget'
              * margins marks a subgroup-by-horizon margin it deems not estimable with an omission
              * marker (e.g. 5bno.<tvar>). because this call passes noestimcheck, margins computes such
              * a margin anyway - so the marker is the only signal separating a real estimate from one
              * produced under protest, and it must be read rather than stripped: stripping the o leaves
              * a token that parses as a plain number, and the non-estimable value is then reported as
              * if it were an estimate. instead drop those horizons from this subgroup and say so;
              * ragged subgroups are already supported below ("not all sgs have all relyrs,
              * necessarily"). the drop must be positional: names, the estimates matrix and the event-study b/V
              * all index the same margins columns, and the matrix concatenation below requires them to
              * stay conformable. the scan, the drop and its caution, the relative-period labels and the
              * positional filter of the table and the event-study b/V live in wooldid_sglbl, shared with the
              * continuous-treatment twin below
              local f2opt
              if "`marginsdof'" != "nose" local f2opt b(`f2bmat') v(`f2vmat')
              else if `f2bonly' local f2opt b(`f2bmat')
              wooldid_sglbl , names(`names') tab(`f9tab') first(`matrixstartgrab') mint(`min_t') sg(`sgcase') tvar(`_t') strip(1.`targetflag') fb(`ifstatement' & `targetflag'==1  & `_t' >= `horizonstarter' & `_t' <= `horizonend' & `subgroups' == `sgcase' & `_t' != 0) rel(`relyrcolumn_s`sgcase'') lbl(relyrlist_s`sgcase'_`horizitem') f2l(f2rl_`horizitem'_s`sgcase') `f2opt'
              if `wdsg_skip' {
                local wdsgskip_`horizitem'_s`sgcase' 1
                continue
              }
              local relyrlist_s`sgcase' `relyrlist_s`sgcase'_`horizitem''
              * this call keeps its variance so the estimability markers exist in fast mode;
              * the variance itself is not part of fast mode's output, so discard it here and
              * leave the se/t/p/interval cells missing
              if "`fastnose'" != "" {
                forval fnj = 2/6 {
                  forval fni = 1/`=colsof(`f9tab')' {
                    matrix `f9tab'[`fnj', `fni'] = .
                  }
                }
              }
              matrix `___`horizitem'_horiz_s`sgcase'' = ( `f9tab'', `relyrcolumn_s`sgcase'')

              * we construct relyrcolumn_s`sgcase' because not all sgs have all relyrs, necessarily
            }
          }
        }
      }



    * joint test the sg effect estimates against each other - are they the same or different?
    * in theory this could be expanded further as well
    * ONE posted margins pass per (estimand x pre/post) serves BOTH the pairwise
    * comparison table and the all-subgroups-equal joint test. the joint p comes from a
    * chain `test` on the posted margins, whose coefficient names are read back off the
    * posted e(b) (never built from subgroup values); contrast(overjoint) is not allowed
    * after a posted pwcompare (r322), so the separate contrast pass is gone. every post
    * is followed by est restore, and the pre-period pass is capture-wrapped because
    * pwcompare hard-errors (r111) where contrast(overjoint) merely no-ops when only one
    * subgroup level is realized in the pre-period subpopulation
    if wordcount("`sglist'") > 1 {
      * under fast mode the pairwise table keeps its point estimates ("." SE cells)
      * but no joint test runs: the pass is not posted (a chain test after a nose post
      * would be r321), so the sgchain/test/restore machinery is skipped entirely
      local sgpost post
      if "`fastnose'" != "" local sgpost
      foreach item in `att' `att_it' `att_i' `att_itime' {
        * pairwise comparisons among the sgs AND the joint test that all sgs are the same
        qui margins [`weight'=`w_`item''] , dydx(`targetflag') subpop(if `ifstatement' & `targetflag'==1 & `t' >= `ttre') noestimcheck over(`subgroups')  pwcompare(effects) `poismarginstext' `marginsdof' `sgpost' `fcnoes'
        if `fcsg' wooldid_fcdeg
        tempname pwsgs_`item'
        matrix `f9tab' = r(table_vs)
        if rowsof(`f9tab') < 6 {
          matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
          matrix rownames `f9tab' = b se t pvalue ll ul
        }
        matrix `pwsgs_`item''  =  `f9tab'[1..6,floor(`=colsof(r(table_vs))'/2)+1..`=colsof(r(table_vs))']'
        * the SAME pass returned the subgroup level margins in r(table); read
        * them here, before wooldid_sgchain (rclass) wipes r()
        if "`sgeff3_`item''" != "" {
          local matrixstartgrab floor(`=colsof(r(b))'/2)+1
          matrix `f9tab' = r(table)
          if rowsof(`f9tab') < 6 {
            matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
            matrix rownames `f9tab' = b se t pvalue ll ul
          }
          matrix `___`item'_s' = `f9tab'[1..6,`matrixstartgrab'..`=colsof(r(b))']'
        }
        if "`sgpost'" != "" {
          wooldid_sgchain, half
          * rank guard: on a rank-deficient posted VCE, -test- silently
          * drops redundant constraints and reports a residual-rank p where
          * contrast(overjoint) reported missing (a silent "." -> 0.0000 flip). when the
          * chain test is not provably full rank, defer to the contrast engine so the
          * reported p is the contrast(overjoint) one by construction
          local sgfallback
          if `sgchainn' > 1 {
            qui test `sgchain'
            if r(df) == `sgchainn' - 1 local joint_`item'_sdiff = r(p)
            else {
              local joint_`item'_sdiff
              local sgfallback 1
            }
          }
          else local joint_`item'_sdiff
          qui est restore `wdfm'
          if "`sgfallback'" != "" {
            qui  margins [`weight'=`w_`item''] , dydx(`targetflag') subpop(if `ifstatement' & `targetflag'==1 & `t' >= `ttre') noestimcheck over(`subgroups') contrast(overjoint)  `poismarginstext' `marginsdof' `fcnoes'
            local joint_`item'_sdiff = r(p)[1,2]
          }
        }
        else local joint_`item'_sdiff

        * repeat for pre-treatment
        if (`espre' > 0 & "`esfixedbaseperiod'" == "") | ("`esfixedbaseperiod'" == "esfixedbaseperiod" & (`esrelativeto' < -1 | (`min_t' > 2 | (`min_t' > 1 & "`timetrends'" == "")))) {
          cap qui margins [`weight'=`w_`item''] , dydx(`targetflag') subpop(if `ifstatement' & `targetflag'==1 & `t' < `ttre' & `_t' != 0 & `ttre' != .) noestimcheck over(`subgroups')  pwcompare(effects) `poismarginstext' `marginsdof' `sgpost' `fcnoes'
          local fcprerc = _rc
          if `fcsg' & `fcprerc' == 0 wooldid_fcdeg
          if `fcprerc' != 0 {
            * the pre-ame only exists for 1 sg (or margins otherwise refused): no joint
            * test and no pairwise rows
            local prejoint_`item'_sdiff
            if "`sgpost'" != "" qui est restore `wdfm'
            * fallback: the level margins were deferred to this pass, which just
            * refused. the plain over(`subgroups') call does NOT refuse here (it merely
            * returns the single realized subgroup), so run it now, after the restore
            if "`sgeff3pre_`item''" != "" {
              * screened like the two twins above; `fcsg' is still 1 here unless an earlier
              * call flagged
              qui margins [`weight'=`w_`item''] , dydx(`targetflag') subpop(if `ifstatement' & `targetflag'==1 & `t' < `ttre' & `_t' != 0) noestimcheck over(`subgroups') `poismarginstext' `marginsdof' `fcnoes'
              if `fcsg' wooldid_fcdeg , levels
              local matrixstartgrab floor(`=colsof(r(b))'/2)+1
              matrix `f9tab' = r(table)
              if rowsof(`f9tab') < 6 {
                matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
                matrix rownames `f9tab' = b se t pvalue ll ul
              }
              matrix `___`item'_pre_s' = `f9tab'[1..6,`matrixstartgrab'..`=colsof(r(b))']'
            }
          }
          else {
            tempname prepwsgs_`item'
            matrix `f9tab' = r(table_vs)
            if rowsof(`f9tab') < 6 {
              matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
              matrix rownames `f9tab' = b se t pvalue ll ul
            }
            matrix `prepwsgs_`item''  =  `f9tab'[1..6,floor(`=colsof(r(table_vs))'/2)+1..`=colsof(r(table_vs))']'
            * level margins off this same pass (before wooldid_sgchain)
            if "`sgeff3pre_`item''" != "" {
              local matrixstartgrab floor(`=colsof(r(b))'/2)+1
              matrix `f9tab' = r(table)
              if rowsof(`f9tab') < 6 {
                matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
                matrix rownames `f9tab' = b se t pvalue ll ul
              }
              matrix `___`item'_pre_s' = `f9tab'[1..6,`matrixstartgrab'..`=colsof(r(b))']'
            }
            * the pairwise rows are stacked into e(pwsgs) iff THIS flag is set - not iff
            * the joint p exists - so a chain-test failure after a successful pwcompare
            * cannot silently shorten e(pwsgs)
            local prepwok_`item' 1
            if "`sgpost'" != "" {
              wooldid_sgchain, half
              * rank guard: see the post-period twin above; a failed or not-full-rank
              * chain test defers to the contrast engine (whose r(p) read keeps its own
              * cap semantics)
              local sgfallback
              if `sgchainn' > 1 {
                cap qui test `sgchain'
                if _rc == 0 & r(df) == `sgchainn' - 1 local prejoint_`item'_sdiff = r(p)
                else {
                  local prejoint_`item'_sdiff
                  local sgfallback 1
                }
              }
              else local prejoint_`item'_sdiff
              qui est restore `wdfm'
              if "`sgfallback'" != "" {
                qui  margins [`weight'=`w_`item''] , dydx(`targetflag') subpop(if `ifstatement' & `targetflag'==1 & `t' < `ttre' & `_t' != 0 & `ttre' != .) noestimcheck over(`subgroups') contrast(overjoint)  `poismarginstext' `marginsdof' `fcnoes'
                cap local prejoint_`item'_sdiff = r(p)[1,2]
                if _rc != 0 local prejoint_`item'_sdiff
              }
            }
            else local prejoint_`item'_sdiff
          }
        }
      }
    }


    * handle the continuous treatments by sg
    if "`contreat'" != "" {
        foreach item in `att' `att_it' `att_i' `att_itime' {
          * posttreatment average marginal effect of the continuous treatment variable
          qui margins [`weight'=`w_`item''] , `contreatelasticitytype'(`contreat') subpop(if `ifstatement' & `targetflag'==1 & `t' >= `ttre'  ) noestimcheck over(`subgroups') `poismarginstextC' `marginsdof' `fcnoes'
          tempname ___C`item'_s
          matrix `f9tab' = r(table)
          if rowsof(`f9tab') < 6 {
            matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
            matrix rownames `f9tab' = b se t pvalue ll ul
          }
          matrix `___C`item'_s' = `f9tab'[1..6,1..`=colsof(r(b))']'
          * AMESE scrub (rows 2..6 = se/t/p/ci across all subgroup columns)
          if `amescrub' {
            forval amer = 1/`=rowsof(`___C`item'_s')' {
              forval amej = `amescrublo'/6 {
                matrix `___C`item'_s'[`amer', `amej'] = .
              }
            }
          }

          * pretreatment average marginal effect of the continuous treatment variable
          if (`espre' > 0 & "`esfixedbaseperiod'" == "") | ("`esfixedbaseperiod'" == "esfixedbaseperiod" & (`esrelativeto' < -1 | (`min_t' > 2 | (`min_t' > 1 & "`timetrends'" == "")))) {
            qui margins [`weight'=`w_`item''] , `contreatelasticitytype'(`contreat') subpop(if `ifstatement' & `targetflag'==1 & `t' < `ttre' & `_t' != 0  ) noestimcheck over(`subgroups') `poismarginstextC' `marginsdof' `fcnoes'
            tempname ___C`item'_pre_s
            matrix `f9tab' = r(table)
            if rowsof(`f9tab') < 6 {
              matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
              matrix rownames `f9tab' = b se t pvalue ll ul
            }
            matrix `___C`item'_pre_s' = `f9tab'[1..6,1..`=colsof(r(b))']'
            * AMESE scrub (see the posttreatment twin)
            if `amescrub' {
              forval amer = 1/`=rowsof(`___C`item'_pre_s')' {
                forval amej = `amescrublo'/6 {
                  matrix `___C`item'_pre_s'[`amer', `amej'] = .
                }
              }
            }
          }

          * average marginal effects by horizon
          if `espre' + `espl' > 0  {
            local horizitem att
            if "`item'" != "att" local horizitem att_it

            foreach sgcase in `sglist' {
              cap confirm  matrix `___`horizitem'_Choriz_s`sgcase''
              * this prevents estimating horizons if done already for a non att; a skipped subgroup
              * is recorded beside the matrix, as at the binary site
              if _rc != 0 & "`wdsgskipC_`horizitem'_s`sgcase''" == "" {
                qui margins [`weight'=`w_`horizitem''] , `contreatelasticitytype'(`contreat') subpop(if `ifstatement' & `targetflag'==1  & `_t' >= `horizonstarter' & `_t' <= `horizonend' & `subgroups' == `sgcase' ) noestimcheck   over(`_t') `poismarginstextC' `marginsdof' `fcnoes'
                tempname ___`horizitem'_Choriz_s`sgcase'
                matrix `f9tab' = r(table)
                if rowsof(`f9tab') < 6 {
                  matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
                  matrix rownames `f9tab' = b se t pvalue ll ul
                }
                * label this call from its own colnames: the binary call's relyr column has already been
                * filtered on that call's omission markers, and margins flags the dose slope independently of
                * the level effect, so the two column sets can differ - concatenating them is a conformability
                * error r(503) wherever an omission drop hits one and not the other. r() is consumed here,
                * before wooldid_sglbl (whose glevelsof fallback is rclass) scans, labels and filters the call
                tempname namegetC relyrcolumn_Cs`sgcase'
                matrix `namegetC' = r(table)[1, 1..`=colsof(r(b))']
                local namesC: colnames `namegetC'
                matrix drop `namegetC'
                local f2kC = cond("`horizitem'" == "att", "ame", "ame_it")
                local f2optC
                if "`marginsdof'" != "nose" | `f2bonly' {
                  tempname f2bmat f2vmat
                  matrix `f2bmat' = r(b)[1, 1..`=colsof(r(b))']
                  local f2optC b(`f2bmat')
                  if "`marginsdof'" != "nose" {
                    matrix `f2vmat' = r(V)[1..`=colsof(r(b))', 1..`=colsof(r(b))']
                    local f2optC b(`f2bmat') v(`f2vmat')
                  }
                }
                * ---- synthesize margins' estimability marker under `nose' --------------------
                * Fast mode asks margins for no variance, and margins' own estimability markers
                * travel with the variance: under `nose' there is no r(Jacobian), no r(V) and no
                * `o.' in the colnames, so a column the full run drops as non-estimable would be
                * printed here instead - including a post-treatment horizon printed as an exact
                * zero, which the help promises cannot happen. randinf() takes this branch on
                * every replication by default, so the real estimability pass (16-60 s per call)
                * is not affordable here and the marker is synthesized instead, by a conjunction:
                * condemn a column iff both (a) its value is zero to tolerance and (b) no cohort
                * occupying that (subgroup, horizon) cell with nonzero estimand weight has a live
                * treated-cell dose slope in e(b).
                *
                * Neither half alone is safe, and the two fail in opposite directions. (a) alone
                * would also condemn an estimable margin whose live coefficients happen to
                * cancel - and contreatcontrols(untreatedZero) defines the reference-period dose
                * to be zero, so that class is not hypothetical. (b) alone condemns estimable
                * rows whenever a live dose-bearing control term contributes to the margin from
                * outside the treated-cell block: controls(c.dose#c.z) loses 16 of them.
                * Requiring both means a false positive needs exact cancellation among live
                * coefficients and no live slope in the cell. Against margins' own df(df_r)
                * verdict the conjunction agrees on 487 of 487 cells across 25 designs - no false
                * positives, no false negatives - at ~0.05 s against 16-60 s for the real pass.
                *
                * Why it agrees rather than merely correlating: under noestimcheck margins
                * computes a non-estimable margin anyway with the omitted coefficients set to
                * zero, so when nothing identified contributes the value is exactly zero - the
                * same condition margins uses to mark the column. That is why (a) and (b) agree
                * everywhere except where a live non-treated-cell term contributes, and why they
                * disagree there in the safe direction. Exactness here is measured, not proved:
                * the check itself is in Stata's C engine, not in margins.ado.
                *
                * Writing `o.' into the colname is the whole edit: wooldid_sglbl already keys its
                * dropped-horizon filter on that marker and slices `tab', b() and v() to match,
                * so the fast run's column set becomes the full run's and everything downstream -
                * the two cautions, the positional table slice, the event-study b/V slice - behaves as it
                * does in the full run. This must sit after the last r() read above: the liveness
                * pass runs gegen and summarize, which clobber r().
                if "`marginsdof'" == "nose" & "`sg1done`horizitem''" == "" {
                  local sg1done`horizitem' 1
                  local sg1dead`horizitem'
                  * the live treated-cell dose slopes, as a cohort-by-horizon lattice. tokens are
                  * <c>.`_i'#<tau>.`_t'#1.`targetflag'#...c.`contreat'; an `o.' anywhere in the
                  * token means margins dropped it, so it is not evidence of life
                  local sg1maxi 0
                  local sg1maxt 0
                  local sg1pairs
                  foreach sg1tok of local bvars {
                    if strpos("`sg1tok'#", "c.`contreat'#") == 0 & strpos("`sg1tok'#", "co.`contreat'#") == 0 continue
                    if strpos("`sg1tok'", "`_i'") == 0 | strpos("`sg1tok'", "`_t'") == 0 continue
                    if strpos("`sg1tok'", "1.`targetflag'") == 0 & strpos("`sg1tok'", "1o.`targetflag'") == 0 continue
                    if strpos("`sg1tok'", "o.") != 0 continue
                    local sg1parts = subinstr("`sg1tok'", "#", " ", .)
                    local sg1c
                    local sg1t
                    foreach sg1pc of local sg1parts {
                      if strpos("`sg1pc'", "`_i'") != 0 & regexm("`sg1pc'", "^([0-9]+)") local sg1c = regexs(1)
                      if strpos("`sg1pc'", "`_t'") != 0 & regexm("`sg1pc'", "^([0-9]+)") local sg1t = regexs(1)
                    }
                    if "`sg1c'" == "" | "`sg1t'" == "" continue
                    if `sg1c' > `sg1maxi' local sg1maxi `sg1c'
                    if `sg1t' > `sg1maxt' local sg1maxt `sg1t'
                    local sg1pairs `sg1pairs' `sg1c'_`sg1t'
                  }
                  tempname sg1L
                  matrix `sg1L' = J(`=max(`sg1maxi',1)', `=max(`sg1maxt',1)', 0)
                  foreach sg1p of local sg1pairs {
                    local sg1c = substr("`sg1p'", 1, strpos("`sg1p'", "_") - 1)
                    local sg1t = substr("`sg1p'", strpos("`sg1p'", "_") + 1, .)
                    matrix `sg1L'[`sg1c', `sg1t'] = 1
                  }
                  tempvar sg1tu sg1lv sg1mx
                  qui gen byte `sg1tu' = (`ifstatement' & `targetflag'==1 & `_t' >= `horizonstarter' & `_t' <= `horizonend')
                  qui gen byte `sg1lv' = 0
                  mata: wooldid_sg1live("`sg1L'", "`_i'", "`_t'", "`w_`horizitem''", "`sg1tu'", "`sg1lv'")
                  qui gegen byte `sg1mx' = max(`sg1lv') if `sg1tu', by(`subgroups' `_t')
                  foreach sg1s of local sglist {
                    forval sg1tt = `horizonstarter'/`horizonend' {
                      qui summ `sg1mx' if `sg1tu' & `subgroups' == `sg1s' & `_t' == `sg1tt', meanonly
                      if r(N) > 0 & r(max) == 0 local sg1dead`horizitem' `sg1dead`horizitem'' `sg1s':`sg1tt'
                    }
                  }
                  cap drop `sg1tu'
                  cap drop `sg1lv'
                  cap drop `sg1mx'
                  matrix drop `sg1L'
                }
                * the conjunction, column by column. `f9tab' row 1 is b, and column j of it is
                * word j of `namesC' - the same pairing wooldid_sglbl relies on. A missing b fails
                * the abs() test, as it should: Stata orders missing above every number
                if "`marginsdof'" == "nose" & "`sg1dead`horizitem''" != "" {
                  local sg1new
                  local sg1j 0
                  foreach sg1nm of local namesC {
                    local ++sg1j
                    if strpos("`sg1nm'", "o.") == 0 & regexm("`sg1nm'", "^([0-9]+)") {
                      local sg1lvl = regexs(1)
                      if strpos(" `sg1dead`horizitem'' ", " `sgcase':`sg1lvl' ") != 0 & abs(`f9tab'[1,`sg1j']) < 1e-12 local sg1nm = subinstr("`sg1nm'", ".", "o.", 1)
                    }
                    local sg1new `sg1new' `sg1nm'
                  }
                  local namesC `sg1new'
                }
                * ---- end of the synthesized estimability marker ---------------------------
                wooldid_sglbl , names(`namesC') tab(`f9tab') mint(`min_t') sg(`sgcase') tvar(`_t') kind(continuous-treatment) fb(`ifstatement' & `targetflag'==1  & `_t' >= `horizonstarter' & `_t' <= `horizonend' & `subgroups' == `sgcase' & `_t' != 0) rel(`relyrcolumn_Cs`sgcase'') lbl(relyrlist_s`sgcase'_`f2kC') f2l(f2rl_`f2kC'_s`sgcase') `f2optC'
                if `wdsg_skip' {
                  local wdsgskipC_`horizitem'_s`sgcase' 1
                  continue
                }
                matrix `___`horizitem'_Choriz_s`sgcase'' = ( `f9tab'', `relyrcolumn_Cs`sgcase'')
                * AMESE scrub: null se/t/p/ci columns of the per-sg ame ES rows
                if `amescrub' {
                  forval amer = 1/`=rowsof(`___`horizitem'_Choriz_s`sgcase'')' {
                    forval amej = `amescrublo'/6 {
                      matrix `___`horizitem'_Choriz_s`sgcase''[`amer', `amej'] = .
                    }
                  }
                }
                * capture event-study b/V (relyr-labeled) for honestdid/lincom/test
                if "`marginsdof'" != "nose" | `f2bonly' {
                  local f2k `f2kC'_s`sgcase'
                  local f2b_`f2k' `f2bmat'
                  if "`marginsdof'" != "nose" local f2v_`f2k' `f2vmat'
                  local f2keys `f2keys' `f2k'
                }
              }
            }
          }
          * end item loop
        }



      *************** joint test the sg AMEs  against each other -
      * see the binary twin above - one posted pwcompare pass per (estimand x pre/post)
      * serves both the pairwise table and the all-subgroups-equal joint test
      if wordcount("`sglist'") > 1 {
        * fast mode: see the binary twin - no post, no joint test under fast mode
        * AMESE: same disablement under cell containment (the SG-equality joint
        * tests run on the invalid ame covariance); pairwise point estimates keep
        * flowing, with their se/t/p/ci cells scrubbed below
        local sgpost post
        if "`fastnose'" != "" local sgpost
        if `amescrub' == 1 local sgpost

        foreach item in `att' `att_it' `att_i' `att_itime' {

          qui margins [`weight'=`w_`item''] , `contreatelasticitytype'(`contreat') subpop(if `ifstatement' & `targetflag'==1 & `t' >= `ttre') `poismarginstextC' noestimcheck over(`subgroups') pwcompare(effects) `marginsdof' `sgpost' `fcnoes'
          tempname pwsgs_C`item'
          matrix `f9tab' = r(table_vs)
          if rowsof(`f9tab') < 6 {
            matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
            matrix rownames `f9tab' = b se t pvalue ll ul
          }
          matrix `pwsgs_C`item''  = `f9tab'[1..6,1..`=colsof(r(table_vs))']'
          * AMESE scrub
          if `amescrub' {
            forval amer = 1/`=rowsof(`pwsgs_C`item'')' {
              forval amej = `amescrublo'/6 {
                matrix `pwsgs_C`item''[`amer', `amej'] = .
              }
            }
          }
          if "`sgpost'" != "" {
            wooldid_sgchain
            * rank guard: see the binary twin
            local sgfallback
            if `sgchainn' > 1 {
              qui test `sgchain'
              if r(df) == `sgchainn' - 1 local joint_C`item'_sdiff = r(p)
              else {
                local joint_C`item'_sdiff
                local sgfallback 1
              }
            }
            else local joint_C`item'_sdiff
            qui est restore `wdfm'
            if "`sgfallback'" != "" {
              qui margins [`weight'=`w_`item''] , `contreatelasticitytype'(`contreat') subpop(if `ifstatement' & `targetflag'==1 & `t' >= `ttre') `poismarginstextC' noestimcheck over(`subgroups') contrast(overjoint) `marginsdof' `fcnoes'
              local joint_C`item'_sdiff = r(p)[1,1]
            }
          }
          else local joint_C`item'_sdiff

          * repeat for pre-treatment
          if (`espre' > 0 & "`esfixedbaseperiod'" == "") | ("`esfixedbaseperiod'" == "esfixedbaseperiod" & (`esrelativeto' < -1 | (`min_t' > 2 | (`min_t' > 1 & "`timetrends'" == "")))) {
            cap qui margins [`weight'=`w_`item''] , `contreatelasticitytype'(`contreat') subpop(if `ifstatement' & `targetflag'==1 & `t' < `ttre' & `_t' != 0 & `ttre' != .) noestimcheck over(`subgroups')  pwcompare(effects) `poismarginstextC' `marginsdof' `sgpost' `fcnoes'
            if _rc != 0 {
              local prejoint_C`item'_sdiff
              if "`sgpost'" != "" qui est restore `wdfm'
            }
            else {
              tempname prepwsgs_C`item'
              matrix `f9tab' = r(table_vs)
              if rowsof(`f9tab') < 6 {
                matrix `f9tab' = `f9tab' \ J(`=6-rowsof(`f9tab')', `=colsof(`f9tab')', .)
                matrix rownames `f9tab' = b se t pvalue ll ul
              }
              matrix `prepwsgs_C`item''  =  `f9tab'[1..6,1..`=colsof(r(table_vs))']'
              * AMESE scrub
              if `amescrub' {
                forval amer = 1/`=rowsof(`prepwsgs_C`item'')' {
                  forval amej = `amescrublo'/6 {
                    matrix `prepwsgs_C`item''[`amer', `amej'] = .
                  }
                }
              }
              * see the binary twin: stacking is gated on this flag, not the joint p
              local prepwok_C`item' 1
              if "`sgpost'" != "" {
                wooldid_sgchain
                * rank guard: see the binary twin
                local sgfallback
                if `sgchainn' > 1 {
                  cap qui test `sgchain'
                  if _rc == 0 & r(df) == `sgchainn' - 1 local prejoint_C`item'_sdiff = r(p)
                  else {
                    local prejoint_C`item'_sdiff
                    local sgfallback 1
                  }
                }
                else local prejoint_C`item'_sdiff
                qui est restore `wdfm'
                if "`sgfallback'" != "" {
                  qui margins [`weight'=`w_`item''] , `contreatelasticitytype'(`contreat') subpop(if `ifstatement' & `targetflag'==1 & `t' < `ttre' & `_t' != 0 & `ttre' != .) noestimcheck over(`subgroups') contrast(overjoint)  `poismarginstextC' `marginsdof' `fcnoes'
                  cap local prejoint_C`item'_sdiff = r(p)[1,1]
                  if _rc != 0 local prejoint_C`item'_sdiff
                }
              }
              else local prejoint_C`item'_sdiff
            }
          }
        }
      }


    }
  }

  * F-collapse: every margins call is behind us - put the full data back
  if "`fcon'" == "1" restore

  if "`verbose'" == "verbose" dis as text "{p 0 4 2}Wooldid has completed estimation of all main effects and is now preparing to present them, as well as preparing to produce event study estimates.{p_end}"




  ***************************************************************************************************************************
  *****************************         CONSTRUCT RESULTS MATRIX TO BE RETURNED & CLEAN UP       ****************************
  ***************************************************************************************************************************


  * begin constructing results matrix
  * initialize column names
  local rownamespool

  * add the main estimates, pre-treatment estimates, and continuous treatment only average marginal effects (and pre-treatment analogues) + spacers
  local firsttimethrough 1
  local roundlist
  if   "`mainpre'" == "1" local roundlist pretreatment
  if "`contreat'" != "" & "`roundlist'" != "" local roundlist pretreatment cont contpre
  if "`contreat'" != "" & "`roundlist'" == "" local roundlist cont

  tempname wdidpooled

  * this processing is to make sure everything is stacked into one matrix and has the right row names and such
  foreach round in main `roundlist' {
    foreach object in `att'  `att_it' `att_i' `att_itime' {
      local processedobject `object'
      if "`round'" == "pretreatment" local processedobject `object'_pre
      if "`round'" == "cont" local processedobject C`object'
      if "`round'" == "contpre" local processedobject C`object'_pre
      if `firsttimethrough' == 1 matrix `wdidpooled' = ( `___`processedobject'',.)
      if `firsttimethrough' == 0 matrix `wdidpooled' = `wdidpooled' \  ( `___`processedobject'',.)
      matrix drop  `___`processedobject''
      local processedobject = subinstr("`processedobject'","Catt","ame",.)
      local processedobject = subinstr("`processedobject'","_pre","",.)
      local eqtext `round'
      if "`round'" == "cont" local eqtext main
      if "`round'" == "contpre" local eqtext pretreatment
      local rownamespool `rownamespool' `eqtext':`processedobject'
      * this rownamespool object will be built up successively across cases
      local firsttimethrough 0
    }
  }

  * if horizon estimates are to be produced, present them here
  if `espre' + `espl'  > 0 {
    if "`att'" == "att" {
      matrix `wdidpooled' = `wdidpooled' \ ( `___att_horiz')
      matrix drop `___att_horiz'
      foreach horiz in `horizlist' {
        local relyr = `horiz' - `min_t' - 1
        local arelyr = abs(`relyr')
        if `relyr' >= 0 local name "post`relyr'"
        if `relyr' < 0 local name "pre`arelyr'"
        local rownamespool `rownamespool' ES_att:`name'
      }
    }
    if "`att_i'" == "att_i"  |  "`att_it'" == "att_it" |  "`att_itime'" == "att_itime" {
      matrix `wdidpooled' = `wdidpooled' \ ( `___att_it_horiz')
      matrix drop `___att_it_horiz'
      foreach horiz in `horizlist' {
        local relyr = `horiz' - `min_t' - 1
        local arelyr = abs(`relyr')
        if `relyr' >= 0 local name "post`relyr'"
        if `relyr' < 0 local name "pre`arelyr'"
        local rownamespool `rownamespool' ES_att_it:`name'
      }
    }
    if "`contreat'" != "" {
      if "`att'" == "att" {
        matrix `wdidpooled' = `wdidpooled' \ ( `___Catt_horiz')
        matrix drop `___Catt_horiz'
        foreach horiz in `horizlist' {
          local relyr = `horiz' - `min_t' - 1
          local arelyr = abs(`relyr')
          if `relyr' >= 0 local name "post`relyr'"
          if `relyr' < 0 local name "pre`arelyr'"
          local rownamespool `rownamespool' ES_ame:`name'
        }
      }
      if "`att_i'" == "att_i"  |  "`att_it'" == "att_it" |  "`att_itime'" == "att_itime" {
        matrix `wdidpooled' = `wdidpooled' \ ( `___Catt_it_horiz')
        matrix drop `___Catt_it_horiz'
        foreach horiz in `horizlist' {
          local relyr = `horiz' - `min_t' - 1
          local arelyr = abs(`relyr')
          if `relyr' >= 0 local name "post`relyr'"
          if `relyr' < 0 local name "pre`arelyr'"
          local rownamespool `rownamespool' ES_ame_it:`name'
        }
      }
    }
  }

  matrix rownames `wdidpooled' = `rownamespool'
  if "`poisson'" == "" matrix colnames `wdidpooled' =  estimate se t p lb`wdlvltxt' ub`wdlvltxt'   relyr
  if "`poisson'" == "poisson" matrix colnames `wdidpooled' =  estimate se `=cond("`impvalues'" != "", "t", "z")' p lb`wdlvltxt' ub`wdlvltxt'   relyr


  * with the success of the above, we should now repeat it by sg

  if "`subgroups'" != "" {
      local sgnum 0
      local sgmatricestodrop
      foreach sgcase in `sglist' {
        *sgpre is for any sg; sghaspre is the sg being looped through. sghaspre yes is a default addressed later and updated only if necessary
        local sghaspre yes
        local ++sgnum
        * begin constructing results matrix
        * initialize column names
        * add the main estimates, pre-treatment estimates, and continuous treatment only average marginal effects (and pre-treatment analogues) + spacers
        local firsttimethrough 1
        local sgrowkeep
        local roundlist
        if  "`sgpre'" == "1" local roundlist pre
        if "`contreat'" != "" & "`roundlist'" != "" local roundlist pre cont contpre
        if "`contreat'" != "" & "`roundlist'" == "" local roundlist cont
        foreach round in main `roundlist' {
          foreach object in `att'  `att_it' `att_i' `att_itime' {
            local processedobject `object'_s
            if "`round'" == "pre" local processedobject `object'_pre_s
            if "`round'" == "cont" local processedobject C`object'_s
            if "`round'" == "contpre" local processedobject C`object'_pre_s

            * we require this since not all SGs have pre-treatment averages manufactured
            local truerow `sgnum'
            if ("`round'" == "pre" | "`round'" == "contpre")  {
              if "`sghaspre'" == "yes" {
                local sgsafetytest: rownames  `___`processedobject''
                local wordcounter 1
                local truerow
                foreach word in `sgsafetytest' {
                  local word = subinstr("`word'","bn.`subgroups'","",.)
                  local word = subinstr("`word'",".`subgroups'","",.)
                  if "`word'" == "`sgcase'" local truerow `wordcounter'
                  * include an adjustment in case only 1 sg realizes in the pre-period
                  * subpopulation: margins then returns the targetflag level rather than an
                  * over() stripe, so `word' carries no subgroup token at all. `sgprelist'
                  * (built beside the pre-period margins call) is the one thing on hand
                  * that names the realizing subgroup, and the equality below is both tests at
                  * once - exactly one realized level, and it is this sgcase's
                  if strpos("`word'","`subgroups'") == 0 & "`sgprelist'" == "`sgcase'" local truerow `wordcounter'
                  local ++wordcounter
                }
                * record the withholding rather than performing it silently. the gate above
                * skips every later round and object once sghaspre is no, so a subgroup enters
                * these three parallel lists exactly once. the reason is the discriminator the
                * site already holds: a subgroup missing from the realized pre-period levels has
                * no pre-period cells to average, while one that is there reached this line
                * because margins returned its level carrying the omission marker, which the
                * strip above cannot turn back into the sg value.
                * the round says which rows go: flipping at pre costs the subgroup every
                * pre-treatment row it would have had (the gate suppresses contpre too), while
                * flipping at contpre costs only the continuous-treatment pre-treatment marginal
                * effect - its pre-treatment att row is already appended and stays. pre precedes
                * contpre in roundlist, so a nocells subgroup always flips at pre and the
                * contpre x nocells pair is unreachable by construction
                if "`truerow'" == "" {
                  local sghaspre no
                  local sgnopre `sgnopre' `sgcase'
                  if strpos(" `sgprelist' ", " `sgcase' ") == 0 local sgnoprewhy `sgnoprewhy' nocells
                  else local sgnoprewhy `sgnoprewhy' omitted
                  if "`round'" == "contpre" local sgnoprerow `sgnoprerow' ame
                  else local sgnoprerow `sgnoprerow' all
                }
              }
              else{
                local truerow
              }
            }

            if `firsttimethrough' == 1 tempname wdid_sg`sgcase'
            if `firsttimethrough' == 1 & ("`sghaspre'" == "yes" | "`round'" == "cont") matrix `wdid_sg`sgcase'' = ( `___`processedobject''[`truerow',1..6],.)
            if `firsttimethrough' == 0 & ("`sghaspre'" == "yes" | "`round'" == "cont") matrix `wdid_sg`sgcase'' = `wdid_sg`sgcase'' \  ( `___`processedobject''[`truerow',1..6],.)
            * record, in (round x object) order, whether this non-ES row was appended, so the
            * rowname filter below can name exactly the rows that exist (see the note there)
            if ("`sghaspre'" == "yes" | "`round'" == "cont") local sgrowkeep `sgrowkeep' 1
            else local sgrowkeep `sgrowkeep' 0
            if  "`truerow'" != "" local firsttimethrough 0
            local sgmatricestodrop `sgmatricestodrop' `___`processedobject''
          }
        }

        * if horizon estimates are to be produced, present them here
        if `espre' + `espl'  > 0 {
          * a subgroup whose event study was skipped entirely (no estimable relative
          * period) has no horizon matrix to append; its ES rownames are empty to match
          cap confirm matrix `___att_horiz_s`sgcase''
          if "`att'" == "att" & _rc == 0 {
            matrix `wdid_sg`sgcase'' = `wdid_sg`sgcase'' \ `___att_horiz_s`sgcase''
            matrix drop `___att_horiz_s`sgcase''
          }
          cap confirm matrix `___att_it_horiz_s`sgcase''
          if ("`att_i'" == "att_i"  |  "`att_it'" == "att_it" |  "`att_itime'" == "att_itime") & _rc == 0 {
            matrix `wdid_sg`sgcase'' = `wdid_sg`sgcase'' \ `___att_it_horiz_s`sgcase''
            matrix drop `___att_it_horiz_s`sgcase''
          }
          if "`contreat'" != "" {
            cap confirm matrix `___att_Choriz_s`sgcase''
            if "`att'" == "att" & _rc == 0 {
              matrix `wdid_sg`sgcase'' = `wdid_sg`sgcase'' \  `___att_Choriz_s`sgcase''
              matrix drop `___att_Choriz_s`sgcase''
            }
            cap confirm matrix `___att_it_Choriz_s`sgcase''
            if ("`att_i'" == "att_i"  |  "`att_it'" == "att_it" |  "`att_itime'" == "att_itime") & _rc == 0 {
              matrix `wdid_sg`sgcase'' = `wdid_sg`sgcase'' \  `___att_it_Choriz_s`sgcase''
              matrix drop `___att_it_Choriz_s`sgcase''
            }
          }
        }

        * ensure sg rownames are stripped of irrelevant es levels
        local rownamessg
        local sgnonesidx 0
        foreach rownametest in `rownamespool' {
          if strpos("`rownametest'","ES_")==0 {
            * the pooled non-ES rownames were generated by the same (round x object) loop that
            * fills `wdid_sg`sgcase'' above, in the same order, so the k-th pooled non-ES name is
            * the k-th sg non-ES row. keep it iff that row was actually appended: naming these
            * rows from the FINAL value of sghaspre instead lets an early pre round append a row
            * whose name a later pre round then suppresses, leaving the namelist shorter than the
            * matrix -- which stata silently pads by repeating the LAST name (r(0), no warning),
            * shifting every later row onto the label of the NEXT quantity and duplicating a colname
            local ++sgnonesidx
            local sgkeeprow : word `sgnonesidx' of `sgrowkeep'
            if "`sgkeeprow'" == "1" local rownamessg `rownamessg' `rownametest'
          }
          else{
            local testtext = subinstr("`rownametest'","ES_att_it:","",.)
            local testtext = subinstr("`testtext'","ES_ame_it:","",.)
            local testtext = subinstr("`testtext'","ES_ame:","",.)
            local testtext = subinstr("`testtext'","ES_att:","",.)
            local testtext = subinstr("`testtext'"," ","",.)
            * each ES block is named from its own estimand's horizon list: att and att_it can keep
            * different horizon sets for a subgroup, and naming both from one list either mislabels
            * rows (stata pads a short namelist by repeating its last name) or errors r(503). the
            * contreat (ES_ame*) rows are named from the AME call's own kept horizons
            local sgeslist `relyrlist_s`sgcase''
            if strpos("`rownametest'","ES_att:") == 1    local sgeslist `relyrlist_s`sgcase'_att'
            if strpos("`rownametest'","ES_att_it:") == 1 local sgeslist `relyrlist_s`sgcase'_att_it'
            if strpos("`rownametest'","ES_ame:") == 1    local sgeslist `relyrlist_s`sgcase'_ame'
            if strpos("`rownametest'","ES_ame_it:") == 1 local sgeslist `relyrlist_s`sgcase'_ame_it'
            if strpos("`sgeslist' ","`testtext' ") != 0 local rownamessg `rownamessg' `rownametest'
            * note: the spaces above are required to avoid triggering "1 is present" when presented with "11"
          }
        }
        matrix rownames `wdid_sg`sgcase'' = `rownamessg'
        local rownamessg`sgcase' `rownamessg'
        if "`poisson'" == "" matrix colnames `wdid_sg`sgcase'' =  estimate se t p lb`wdlvltxt' ub`wdlvltxt'   relyr
        if "`poisson'" == "poisson" matrix colnames `wdid_sg`sgcase'' =  estimate se z p lb`wdlvltxt' ub`wdlvltxt'   relyr


      }

      foreach matdrop in `sgmatricestodrop' {
        * do matrix clean up
        cap matrix drop `matdrop'
      }


    ******* give column names to the pwsgs matrices; their default rownames are ok i think with eq name modifications
    ******* also, stack them into one
    if wordcount("`sglist'") > 1 {
      tempname pwsgs
      local itemround 0
      foreach item in `att'  `att_it' `att_i' `att_itime' {
        matrix rownames `pwsgs_`item'' = `item':
        if `itemround' == 0 matrix `pwsgs' = `pwsgs_`item''
        if `itemround' == 1 matrix `pwsgs' = `pwsgs' \ `pwsgs_`item''
        matrix drop `pwsgs_`item''
        local itemround 1
        if ("`prepwok_`item''" !=  "") & ( (`espre' > 0 & "`esfixedbaseperiod'" == "") | ("`esfixedbaseperiod'" == "esfixedbaseperiod" & (`esrelativeto' < -1 | (`min_t' > 2 | (`min_t' > 1 & "`timetrends'" == "")))) ){
            matrix rownames `prepwsgs_`item'' = pre_`item':
            matrix `pwsgs' = `pwsgs' \ `prepwsgs_`item''
            matrix drop `prepwsgs_`item''
        }
      }
      if "`contreat'" != ""  {
        foreach item in `att'  `att_it' `att_i' `att_itime' {
          local itemtext = subinstr("`item'","att","ame",.)
          matrix rownames `pwsgs_C`item'' = `itemtext':
          matrix `pwsgs' = `pwsgs' \ `pwsgs_C`item''
          matrix drop `pwsgs_C`item''
          if ("`prepwok_C`item''" != "") & ( (`espre' > 0 & "`esfixedbaseperiod'" == "") | ("`esfixedbaseperiod'" == "esfixedbaseperiod" & (`esrelativeto' < -1 | (`min_t' > 2 | (`min_t' > 1 & "`timetrends'" == ""))))) {
                matrix rownames `prepwsgs_C`item'' = pre_`itemtext':
                matrix `pwsgs' = `pwsgs' \ `prepwsgs_C`item''
                matrix drop `prepwsgs_C`item''
          }
        }
      }
      if "`poisson'" == "" matrix colnames `pwsgs' =  estimate se t p lb`wdlvltxt' ub`wdlvltxt'
      if "`poisson'" == "poisson" matrix colnames `pwsgs' =  estimate se z p lb`wdlvltxt' ub`wdlvltxt'

    }
  }







  ***************************************************************************************************************************
  ****************************         EVENT-STUDY COMPOSITION DIAGNOSTICS       **************************************
  ***************************************************************************************************************************
  * per reported horizon: distinct treatment-onset cohorts, distinct units of i (= the number of
  * unit-by-period coefficients averaged at that horizon), distinct clusters, estimation-sample
  * observations, and the horizon's share of the reported-window treated weight under both weight
  * concepts the event studies use (w_att = w; w_att_it = that divided by
  * the i-by-t cell weight total, replicating the weight construction above - the tempvars
  * themselves are estimand-gated and w_per_it is already dropped, so the shares are recomputed
  * here so the matrix has fixed width regardless of which estimands were requested). rows come
  * from the SAME relyrcolumn / relyrcolumn_s<sg> sources as the reported ES matrices, so they
  * align one-for-one with the ES_* blocks (horizons without a surviving coefficient get no row).
  * composition is a descriptive counts-and-totals screen, not a test: flat columns rule out
  * changes in these REPORTED summaries (a cohort entering/leaving, a unit-count or weight-mass
  * shift); they do not rule out turnover of WHICH units contribute at unchanged counts, since
  * identities are not stored. moving columns do not by themselves establish composition bias.
  * this block runs NO margins call and NO e-class command, so the active e() is untouched and no
  * est restore is needed. it DOES clear r(); nothing between here and the ereturn post consumes
  * r(). gtools by() is hash-based: the user's sort order is not disturbed.
  local f8keys
  * skipped inside replication calls: this block only fills e(escomp*), which the
  * bootstrap and randomization-inference engines never read (they consume coefficients), so it is
  * pure cost there - measured at 8-16% of rep-loop time on a realistic panel
  if `espre' + `espl' > 0 & "`wdrepmode'" != "1" {
    tempvar f8wa f8wpit f8wit
    qui gen double `f8wa' = `w'
    qui gegen double `f8wpit' = total(`esamp' * `w'), by(`i' `t')
    qui gen double `f8wit' = `f8wa'/`f8wpit'
    qui replace `f8wit' = 0 if `f8wit' == .
    local f8cluster
    if "`cluster'" != "" & wordcount("`cluster'") == 1 local f8cluster `cluster'
    tempvar f8in f8tagc f8tagi f8tagcl f8tagt f8nc f8nu f8ncl f8n f8w f8wi
    qui gen byte `f8in' = (`esamp' == 1 & `targetflag' == 1 & `_t' >= `horizonstarter' & `_t' <= `horizonend')
    qui gegen byte   `f8tagc'  = tag(`_t' `ttre') if `f8in'
    qui gegen byte   `f8tagi'  = tag(`_t' `_i')   if `f8in'
    qui gegen byte   `f8tagt'  = tag(`_t')        if `f8in'
    qui gegen long   `f8nc'    = total(`f8tagc') if `f8in', by(`_t')
    qui gegen long   `f8nu'    = total(`f8tagi') if `f8in', by(`_t')
    if "`f8cluster'" != "" {
      qui gegen byte `f8tagcl' = tag(`_t' `f8cluster') if `f8in'
      qui gegen long `f8ncl'   = total(`f8tagcl') if `f8in', by(`_t')
    }
    else {
      qui gen byte `f8tagcl' = .
      qui gen double `f8ncl' = .
    }
    qui gegen long   `f8n'     = count(1)       if `f8in', by(`_t')
    qui gegen double `f8w'     = total(`f8wa')  if `f8in', by(`_t')
    qui gegen double `f8wi'    = total(`f8wit') if `f8in', by(`_t')
    tempname f8raw
    cap mkmat `_t' `f8nc' `f8nu' `f8ncl' `f8n' `f8w' `f8wi' if `f8tagt' == 1, matrix(`f8raw')
    local f8rawrc = _rc
    cap drop `f8in' `f8tagc' `f8tagi' `f8tagcl' `f8tagt' `f8nc' `f8nu' `f8ncl' `f8n' `f8w' `f8wi'
    if `f8rawrc' == 0 {
      tempname f8m
      local f8nr = rowsof(`relyrcolumn')
      matrix `f8m' = J(`f8nr', 8, 0)
      local f8wtot = 0
      local f8witot = 0
      local f8rn
      forval f8i = 1/`f8nr' {
        local f8rv = `relyrcolumn'[`f8i',1]
        local f8h  = `f8rv' + `min_t' + 1
        if `f8rv' < 0 local f8rn `f8rn' pre`=abs(`f8rv')'
        else local f8rn `f8rn' post`f8rv'
        matrix `f8m'[`f8i',8] = `f8rv'
        forval f8r = 1/`=rowsof(`f8raw')' {
          if `f8raw'[`f8r',1] == `f8h' {
            matrix `f8m'[`f8i',1] = `f8raw'[`f8r',2]
            matrix `f8m'[`f8i',2] = `f8raw'[`f8r',3]
            matrix `f8m'[`f8i',3] = `f8raw'[`f8r',4]
            matrix `f8m'[`f8i',4] = `f8raw'[`f8r',5]
            matrix `f8m'[`f8i',5] = `f8raw'[`f8r',6]
            matrix `f8m'[`f8i',6] = `f8raw'[`f8r',6]
            matrix `f8m'[`f8i',7] = `f8raw'[`f8r',7]
            local f8wtot = `f8wtot' + `f8raw'[`f8r',6]
            local f8witot = `f8witot' + `f8raw'[`f8r',7]
          }
        }
      }
      * share denominators accumulate over the matched (reported) horizons only, so each
      * share column sums to 1 by construction
      forval f8i = 1/`f8nr' {
        if `f8wtot' > 0 & `f8wtot' < .   matrix `f8m'[`f8i',6] = `f8m'[`f8i',6]/`f8wtot'
        if `f8witot' > 0 & `f8witot' < . matrix `f8m'[`f8i',7] = `f8m'[`f8i',7]/`f8witot'
      }
      matrix rownames `f8m' = `f8rn'
      matrix colnames `f8m' = ncohorts nunits nclusters nobs sumw_att wshare_att wshare_att_it relyr
      local f8mat_main `f8m'
      local f8keys `f8keys' main
      * reference-pool and whole-treated-sample coverage scalars (the reported window need not
      * exhaust the treated sample; under esfixedbaseperiod no reference stats exist elsewhere)
      tempvar f8refc f8refu
      qui count if `esamp' == 1 & `_t' == 0 & `ttre' != .
      local f8refN = r(N)
      qui gegen byte `f8refc' = tag(`ttre') if `esamp' == 1 & `_t' == 0 & `ttre' != .
      qui gegen byte `f8refu' = tag(`i')    if `esamp' == 1 & `_t' == 0 & `ttre' != .
      qui count if `f8refc' == 1
      local f8refncoh = r(N)
      qui count if `f8refu' == 1
      local f8refnunits = r(N)
      qui drop `f8refc' `f8refu'
      qui sum `f8wa' if `esamp' == 1 & `_t' == 0 & `ttre' != ., meanonly
      local f8refW = cond(r(N) > 0, r(sum), 0)
      qui count if `esamp' == 1 & `ttre' != .
      local f8trtN = r(N)
      qui sum `f8wa' if `esamp' == 1 & `ttre' != ., meanonly
      local f8trtW = cond(r(N) > 0, r(sum), 0)
    }
    cap matrix drop `f8raw'

    * ---- subgroup scopes: one extra pass keyed on (_t, sg) covers every subgroup at once ----
    if "`subgroups'" != "" {
      tempvar f8sin f8stagc f8stagi f8stagcl f8stagt f8snc f8snu f8sncl f8sn f8sw f8swi
      qui gen byte `f8sin' = (`esamp' == 1 & `targetflag' == 1 & `_t' >= `horizonstarter' & `_t' <= `horizonend' & `subgroups' < .)
      qui gegen byte   `f8stagc'  = tag(`_t' `subgroups' `ttre') if `f8sin'
      qui gegen byte   `f8stagi'  = tag(`_t' `subgroups' `_i')   if `f8sin'
      qui gegen byte   `f8stagt'  = tag(`_t' `subgroups')        if `f8sin'
      qui gegen long   `f8snc'    = total(`f8stagc') if `f8sin', by(`_t' `subgroups')
      qui gegen long   `f8snu'    = total(`f8stagi') if `f8sin', by(`_t' `subgroups')
      if "`f8cluster'" != "" {
        qui gegen byte `f8stagcl' = tag(`_t' `subgroups' `f8cluster') if `f8sin'
        qui gegen long `f8sncl'   = total(`f8stagcl') if `f8sin', by(`_t' `subgroups')
      }
      else {
        qui gen byte `f8stagcl' = .
        qui gen double `f8sncl' = .
      }
      qui gegen long   `f8sn'     = count(1)        if `f8sin', by(`_t' `subgroups')
      qui gegen double `f8sw'     = total(`f8wa')   if `f8sin', by(`_t' `subgroups')
      qui gegen double `f8swi'    = total(`f8wit')  if `f8sin', by(`_t' `subgroups')
      tempname f8sraw
      cap mkmat `_t' `subgroups' `f8snc' `f8snu' `f8sncl' `f8sn' `f8sw' `f8swi' if `f8stagt' == 1, matrix(`f8sraw')
      local f8srawrc = _rc
      cap drop `f8sin' `f8stagc' `f8stagi' `f8stagcl' `f8stagt' `f8snc' `f8snu' `f8sncl' `f8sn' `f8sw' `f8swi'
      if `f8srawrc' == 0 {
        foreach sgcase in `sglist' {
          cap confirm matrix `relyrcolumn_s`sgcase''
          if _rc == 0 {
            tempname f8sm
            local f8snr = rowsof(`relyrcolumn_s`sgcase'')
            matrix `f8sm' = J(`f8snr', 8, 0)
            local f8swtot = 0
            local f8switot = 0
            local f8srn
            forval f8i = 1/`f8snr' {
              local f8rv = `relyrcolumn_s`sgcase''[`f8i',1]
              local f8h  = `f8rv' + `min_t' + 1
              if `f8rv' < 0 local f8srn `f8srn' pre`=abs(`f8rv')'
              else local f8srn `f8srn' post`f8rv'
              matrix `f8sm'[`f8i',8] = `f8rv'
              forval f8r = 1/`=rowsof(`f8sraw')' {
                if `f8sraw'[`f8r',1] == `f8h' & `f8sraw'[`f8r',2] == `sgcase' {
                  matrix `f8sm'[`f8i',1] = `f8sraw'[`f8r',3]
                  matrix `f8sm'[`f8i',2] = `f8sraw'[`f8r',4]
                  matrix `f8sm'[`f8i',3] = `f8sraw'[`f8r',5]
                  matrix `f8sm'[`f8i',4] = `f8sraw'[`f8r',6]
                  matrix `f8sm'[`f8i',5] = `f8sraw'[`f8r',7]
                  matrix `f8sm'[`f8i',6] = `f8sraw'[`f8r',7]
                  matrix `f8sm'[`f8i',7] = `f8sraw'[`f8r',8]
                  local f8swtot = `f8swtot' + `f8sraw'[`f8r',7]
                  local f8switot = `f8switot' + `f8sraw'[`f8r',8]
                }
              }
            }
            forval f8i = 1/`f8snr' {
              if `f8swtot' > 0 & `f8swtot' < .   matrix `f8sm'[`f8i',6] = `f8sm'[`f8i',6]/`f8swtot'
              if `f8switot' > 0 & `f8switot' < . matrix `f8sm'[`f8i',7] = `f8sm'[`f8i',7]/`f8switot'
            }
            matrix rownames `f8sm' = `f8srn'
            matrix colnames `f8sm' = ncohorts nunits nclusters nobs sumw_att wshare_att wshare_att_it relyr
            local f8mat_s`sgcase' `f8sm'
            local f8keys `f8keys' s`sgcase'
          }
        }
      }
      cap matrix drop `f8sraw'
    }
    cap drop `f8wa' `f8wpit' `f8wit'
  }

  ***************************************************************************************************************************
  ***************************************         PRESENT AND RETURN THE RESULTS       **************************************
  ***************************************************************************************************************************

  ******************* In the first block, we signal that results are coming,
  * list the sample N and number of clusters
  * present diagnostics on sample size in the pre-treatment group if not using esfixed base
  * present some R^2 measures
  * and then present some basic summary statistics

  * result presentation must start with posting items to e - allows saving as .ster and using esttab
  * this also clears e
  tempname eb
  tempname ev
  tempname ebformer
  matrix `ebformer' = `wdidpooled'
  local rownamespool = subinstr("`rownamespool'",":","_",.)

  * the plan is just to push through result estimates and SEs to e(b) and e(V)
  * without giving any information about covariance (which we did not estimate anyway)
  * this means we will get the correct coef and SE when using esttab... but you won't be able to test estimates against each other, use lincom to combine estimates, etc.
  if "`subgroups'" != "" {
      foreach sgcase in `sglist' {
        matrix `ebformer' = `ebformer' \ `wdid_sg`sgcase''
        local rownamespool_sginj = subinstr("`rownamessg`sgcase''",":","_SG`sgcase'_",.)
        local rownamespool `rownamespool' `rownamespool_sginj'
      }
  }

  * ereturn post cannot accept missing coefficients, so the voided ame
  * entries re-enter e(b) as the regression's structural zeros (that one raw surface
  * is out of reach - the named caution says so); every wooldid-native surface
  * (display, wdidmainresults, sg matrices, plots) keeps them missing
  if `amevoid' {
    forval r6r = 1/`=rowsof(`ebformer')' {
      if `ebformer'[`r6r', 1] >= . matrix `ebformer'[`r6r', 1] = 0
    }
  }

  * AMESE generic guard: identical-SE collapse signature scan (caution only; the
  * structural predicate above is the enforcement layer, and already-scrubbed runs
  * have nothing left to scan)
  if "`cluster'" != "" & `amescrub' == 0 & "`fastnose'" == "" {
    wooldid_amescreen , mode(sescan) semat(`ebformer')
  }

  matrix `eb' = `ebformer'[1..`=rowsof(`ebformer')',1]'
  matrix `ev' = diag(hadamard(`ebformer'[1..`=rowsof(`ebformer')',2],`ebformer'[1..`=rowsof(`ebformer')',2]))
  matrix rownames `ev' = :
  matrix rownames `eb' = :
  matrix colnames `ev' = :
  matrix colnames `eb' = :
  matrix rownames `ev' = `rownamespool'
  matrix colnames `ev' = `rownamespool'
  matrix colnames `eb' = `rownamespool'
  matrix rownames `eb' = `y'

  * the return statement also passes N and dof count and the function flagging the estimation sample
  cap ereturn post `eb' `ev', esample(`esamp') depname(`y') obs(`N') dof(`df_r')
  local evpostrc = _rc
  if `evpostrc' != 0 {
    * partial-identification rescue: ereturn post rejects a VCE carrying ANY missing diagonal cell,
    * so one estimand with an unidentified SE (an IM ttest with a single contributing cluster, or a
    * row nulled by the IM degeneracy guard) would otherwise cost every OTHER estimand its posted
    * variance. When at least one estimand IS identified, replace the missing diagonal cells with a
    * negative sentinel: Stata accepts it and every display/inference surface renders it as a
    * missing standard error (ereturn display/esttab show ., test drops the constraint, lincom
    * returns ., sqrt() of it is missing), so nothing is fabricated. Runs with no identified
    * estimand at all keep the b-only fallback below.
    local evpostgood 0
    local evpostmiss 0
    * capture the count now: a successful ereturn post consumes `eb'/`ev', so their
    * dimensions are no longer available when e(caution_V) below is posted
    local evposttotal = colsof(`ev')
    forval evpostd = 1/`evposttotal' {
      if missing(`ev'[`evpostd',`evpostd']) local ++evpostmiss
      else if `ev'[`evpostd',`evpostd'] > 0 & `ev'[`evpostd',`evpostd'] < . local ++evpostgood
    }
    if `evpostgood' > 0 & `evpostmiss' > 0 {
      forval evpostd = 1/`=colsof(`ev')' {
        if missing(`ev'[`evpostd',`evpostd']) matrix `ev'[`evpostd',`evpostd'] = -1e100
      }
      cap ereturn post `eb' `ev', esample(`esamp') depname(`y') obs(`N') dof(`df_r')
      local evpostrc = _rc
      if `evpostrc' == 0 {
        ereturn local caution_V "e(V) contains placeholder values for the `evpostmiss' of `evposttotal' estimates for which standard errors could not be estimated."
      }
    }
    if `evpostrc' != 0 {
      cap ereturn post `eb' , esample(`esamp') depname(`y') obs(`N') dof(`df_r')
      if _rc != 0 ereturn post   , esample(`esamp') depname(`y') obs(`N') dof(`df_r')
    }
  }


  * under impvalues the reference distribution the table actually used is IM's row-specific
  * t(q-1), not the stage-1 residual df that dof() just posted. Overwrite e(df_r) with the
  * minimum IM df across the reported rows so a hand-run ereturn display / lincom / test /
  * esttab is conservative against the printed table instead of narrower than it, and keep
  * the analytic value as the hidden twin - the convention wooldid_bootwire uses for the
  * bootstrap reference distribution. Never missing: the normal fallback is
  * anti-conservative against every row's t. The reduction and the ereturns live in a
  * subprogram (wooldid_worker is at the compiled-size ceiling); an eclass subprogram's
  * ereturns persist into the caller's e(), the way wooldid_ptp's do. Note the e(iteffects)
  * cells are stage-1 regression coefficients, computed before this point on `df_r', so they
  * remain on e(df_r_analytic).
  if "`impvalues'" != "" & "`imdflist'" != "" wooldid_imdf , dfl(`imdflist') ana(`df_r')

  * return the command line input and estimate_type
  * expose captured event-study b/V (honestdid/lincom/test compatible), after the post
  * f2held collects the families whose covariance is withheld under cell containment on a
  * bootstrap() run; wooldid_bootwire posts the replication covariance for
  * exactly those. f2cwh
  * collects every family withheld under containment, a voided ame block aside (its b is
  * withheld too and the void caution says why), for the analytic band's partial-band caution
  local f2held
  local f2cwh
  foreach f2ky of local f2keys {
    local f2bm `f2b_`f2ky''
    local f2vm `f2v_`f2ky''
    local f2rl `f2rl_`f2ky''
    if "`f2bm'" != "" & "`f2rl'" != "" {
      if `=colsof(`f2bm')' == `:list sizeof f2rl' & `=colsof(`f2bm')' > 0 {
        cap mata: st_matrix("`f2bm'", st_matrix("`f2bm'"))
        matrix colnames `f2bm' = `f2rl'
        * fast mode captures b alone (`f2bonly' at the nose switch), so there is nothing
        * to stripe here and nothing to score below: f2ok stays 0 and the family posts its
        * coefficients without e(V_es_*)
        if "`f2vm'" != "" {
          cap mata: st_matrix("`f2vm'", st_matrix("`f2vm'"))
          matrix colnames `f2vm' = `f2rl'
          matrix rownames `f2vm' = `f2rl'
        }
        local f2np 0
        foreach f2t of local f2rl {
          if substr("`f2t'",1,3) == "pre" local ++f2np
        }
        * skip a fully non-identified VCV (e.g. timetrends): no positive-finite diagonal.
        * also count the degenerate rows (zero/missing/negative diagonals): a partially degenerate
        * family still posts, since structural zeros are genuine margins output, and is recorded
        * by the e(caution_V_es_*) local and the e(es_ndegen_*) scalar below
        local f2ok 0
        local f2nbad 0
        local f2k 0
        if "`f2vm'" != "" local f2k = colsof(`f2vm')
        forval f2d = 1/`f2k' {
          if `f2vm'[`f2d',`f2d'] > 0 & `f2vm'[`f2d',`f2d'] < . local f2ok 1
          else local ++f2nbad
        }
        * the point estimates post even when no diagonal is usable: a family whose covariance is
        * entirely non-identified - an all-zero VCE, or timetrends - still has meaningful
        * estimates, and withholding them would take the honestdid and pretrendtest inputs down
        * with the inference. the covariance still posts only when some diagonal entry is positive
        * and finite.
        * under a voided ame block the captured points are structural zeros, so b_es_ame* is
        * withheld along with V_es_ame*; f2ok=0 is not guaranteed to catch this on its own
        if !(`amevoid' & strpos("`f2ky'", "ame") == 1) cap ereturn matrix b_es_`f2ky' = `f2bm'
        cap ereturn scalar numpre_`f2ky' = `f2np'
        if `f2ok' {
          * AMESE: withhold e(V_es_ame*) under cell containment — the captured V is
          * not the sampling covariance of the ame estimates (honestdid/lincom/test
          * consumers would ingest it silently); the points still post above
          local f2vrc 111
          if !(`amescrub' & strpos("`f2ky'", "ame") == 1) {
            cap ereturn matrix V_es_`f2ky' = `f2vm'
            local f2vrc = _rc
          }
          else {
            if "`bootstrap'" != "" & "`wdrepmode'" == "" local f2held `f2held' `f2ky'
            if !`amevoid' local f2cwh `f2cwh' `f2ky'
          }
          if `f2vrc' == 0 & `f2nbad' > 0 {
            cap ereturn local caution_V_es_`f2ky' "e(V_es_`f2ky') contains placeholder and invalid values for `f2nbad' of `f2k' horizons."
            cap ereturn scalar es_ndegen_`f2ky' = `f2nbad'
          }
        }
      }
    }
  }
  if "`f2held'" != "" ereturn hidden local wdid_vesheld `f2held'
  * expose the ATT(g,t) building blocks, after the post
  if "`iteffects'" != "" {
    if `gtn' > 0 {
      cap ereturn matrix iteffects = `gtm'
      local gtprc = _rc
      if `gtprc' != 0 wooldid_lead dis as text "{p 0 4 2}Caution: e(iteffects) could not be returned (rc `gtprc').{p_end}"
      * the containment count. `gtcontain' is 0 unless the screen above ran
      if `gtprc' == 0 & `gtcontain' > 0 cap ereturn scalar it_ncontained = `gtcontain'
      * the degeneracy count is always posted
      if `gtprc' == 0 & `gtndegen' > 0 cap ereturn scalar it_ndegen = `gtndegen'
    }
    else wooldid_lead dis as text "{p 0 4 2}Caution: iteffects found no cohort-by-relative-period main-effect coefficients to report.{p_end}"
  }
  * expose event-study composition diagnostics, after the post
  foreach f8ky of local f8keys {
    local f8mm `f8mat_`f8ky''
    if "`f8mm'" != "" {
      if "`f8ky'" == "main" cap ereturn matrix escomp = `f8mm', copy
      else cap ereturn matrix escomp_`f8ky' = `f8mm', copy
    }
  }
  if strpos("`f8keys'", "main") != 0 {
    cap ereturn scalar escomp_refN = `f8refN'
    cap ereturn scalar escomp_refnunits = `f8refnunits'
    cap ereturn scalar escomp_refncoh = `f8refncoh'
    cap ereturn scalar escomp_refW = `f8refW'
    cap ereturn scalar escomp_trtN = `f8trtN'
    cap ereturn scalar escomp_trtW = `f8trtW'
  }
  * prefix the command name so e(cmdline) matches the Stata convention (the worker's `0' is
  * never rewritten, so this single posting site is authoritative)
  ereturn local cmdline `"wooldid `0'"'
  * posted here rather than as the worker's last statement: a failure in the display or plot
  * stages must still leave e(cmd) set, or the shell's replay refusal is unreachable and a bare
  * wooldid falls through to a syntax error
  ereturn local cmd "wooldid"
  local estimate_type "pooled_reference_period"
  if "`esfixedbaseperiod'" != "" local estimate_type "fixed_reference_period"
  ereturn local estimate_type "`estimate_type'"





  * ship every remaining result and the display-state macros to e() BEFORE any display runs.
  * the presentation itself lives in wooldid_display / wooldid_esplots (the worker is near
  * stata's per-program compiled-size ceiling), and those subprograms read e() only - which
  * is also what makes replay (typing wooldid alone after estimation) possible. the hidden
  * wdid_* display-state macros are appended at the end
  if "`summarystats'" != "" {
    ereturn matrix summarystats = `summarystats'

    * most summary stats will live in the summary stats matrix, but these may be worth returning on their own
    ereturn scalar ypre_mean = `ypre_mean'
    ereturn scalar ypre_med =  `ypre_med'
    ereturn scalar ypre_sd =  `ypre_sd'
    ereturn scalar ypre_iqr =  `ypre_iqr'

    if "`contreat'" != "" {
      * under untreatedZero, pre-treatment contreat stats are never computed (see the matching guard in the summarystats block), so do not ereturn them
      if "`contreatcontrols'" != "untreatedZero" {
        ereturn scalar contreatpre_mean = `contreatpre_mean'
        ereturn scalar contreatpre_med =  `contreatpre_med'
        ereturn scalar contreatpre_sd =  `contreatpre_sd'
      }
      ereturn scalar contreatpost_mean = `contreatpost_mean'
      ereturn scalar contreatpost_med =  `contreatpost_med'
      ereturn scalar contreatpost_sd =  `contreatpost_sd'
      ereturn scalar contreat_mean = `contreat_mean'
      ereturn scalar contreat_med =  `contreat_med'
      ereturn scalar contreat_sd =  `contreat_sd'
    }
  }

  * return various scalars and summary stats
  local r2list r2 r2adj r2_within r2_withinadj F
  if "`poisson'" == "poisson" local r2list r2pseud chi2
  local r2list `r2list' rmse rss
  foreach scalar in N Nclus ll ll_0 `r2list'   {
    if "``scalar''" != "." ereturn scalar `scalar' = ``scalar''
  }
  ereturn scalar N_dropped = `droppedobs'
  * posted only when the dose-variation check dropped cells, as e(it_ncontained) is
  if `wdctndrop' > 0 ereturn scalar contreat_ndropcells = `wdctndrop'

  * one disclosure contract for what e(V) is on this run. the four states the package can post
  * are: "analytic-diagonal" (variances only, no covariance - a cross-estimate test on it is not
  * valid), "analytic-blocks" (as diagonal, plus real within-family event-study blocks where
  * they exist), "bootstrap" (the full replication covariance, with e(df_r) aligned so a hand
  * test reproduces the Wald display), and "absent" (a randinf() run under fastnose posts none).
  * the marker is machine-readable so downstream code can check rather than infer; the help
  * states what each means and what survives a replay
  cap confirm matrix e(V)
  local wdhasv = (_rc == 0)
  ereturn hidden local wdid_vcvstate = cond(`wdhasv', "analytic-diagonal", "absent")

  * splice the within-family event-study covariance blocks into e(V) - the one set of
  * off-diagonals wooldid has and does not otherwise post. Runs after the event-study block
  * above (which posts the e(V_es_*) it reads) and after the vcvstate line (which it overwrites
  * with "analytic-blocks" when a block actually lands). Body in a subprogram: wooldid_worker is
  * at the per-program compiled-size ceiling.
  * Skipped inside a replication (wdrepmode): a nested bootstrap/randinf call is read for its
  * coefficients and, under ritstat, its e(V) diagonal - never for e(V)'s off-diagonals - so
  * splicing there is pure cost, one Mata call per family per replication
  if `wdhasv' & "`wdrepmode'" == "" wooldid_vsplice , sgl(`sglist')

  * post the conventional names alongside wooldid's own, so estout, esttab and anything else
  * keying on Stata's usual cluster and variance entries finds them. pure addition: e(Nclus)
  * and e(wdid_vcespec) are unchanged, and nothing that already reads them moves.
  if "`Nclus'" != "." & "`Nclus'" != "" ereturn scalar N_clust = `Nclus'
  * e(clustvar) names the design and stands whether or not a variance was posted; e(vce)
  * and e(vcetype) name what e(V) IS, so a run that posted none leaves them empty rather
  * than labelling an absent matrix (the randomization-inference wire does the same thing)
  * (under impvalues, which requires cluster(), e(V) holds the Ibragimov-Muller variances)
  if "`cluster'" != "" ereturn local clustvar `cluster'
  if `wdhasv' {
    ereturn local vce = cond("`impvalues'" != "", "impvalues", cond("`cluster'" != "", "cluster", "robust"))
    ereturn local vcetype = cond("`impvalues'" != "", "IM", "Robust")
  }

  if "`subgroups'" != "" {
    if wordcount("`sglist'") > 1 {
      ereturn matrix pwsgs = `pwsgs'
      foreach item in `att'  `att_it' `att_i' `att_itime' {
        if "`joint_`item'_sdiff'" != "" ereturn scalar joint_`item'_allsgssame =   `joint_`item'_sdiff'
        if "`prejoint_`item'_sdiff'" != "" ereturn scalar joint_pre_`item'_allsgssame =   `prejoint_`item'_sdiff'
      }
      if "`contreat'" != "" {
        foreach item in `att'  `att_it' `att_i' `att_itime' {
          local itemtext = subinstr("`item'","att","ame",.)
          if "`joint_C`item'_sdiff'" != "" ereturn scalar joint_`itemtext'_allsgssame =   `joint_C`item'_sdiff'
          if "`prejoint_C`item'_sdiff'" != "" ereturn scalar joint_pre_`itemtext'_allsgssame =   `prejoint_C`item'_sdiff'
        }
      }
    }
  }

  *return the histogram matrix
  if "`histogramcohorteffects'" != "" ereturn matrix histogramestimates = `___hist'

  * ship remaining matrices into ereturn
  if "`subgroups'" != "" {
    foreach sgcase in `sglist' {
      ereturn matrix wdidsgresults_`sgcase'  = `wdid_sg`sgcase''
    }
  }

  ereturn matrix wdidmainresults = `wdidpooled'

  * the simulated analytic simultaneous band, opt-in and defaulted off. Skipped under
  * bootstrap(), where wooldid_bootwire builds the band from the replications instead and
  * would otherwise overwrite this one; refused outright under randinf() in wooldid_validate.
  * Runs after the results tables are posted, because it adds the band's columns to them.
  * Body in a subprogram (worker size ceiling)
  if "`simultaneousbands'" != "" & "`bootstrap'" == "" wooldid_esband , mode(analytic) level(`wdlvl') sgl(`sglist') dfr(`df_r') vheld(`f2cwh') rseed(`rseed')

  *** finally, return the CFX plots
  * the margins-inherited row stripes embed wooldid tempvar names, which are volatile across
  * runs: two identical calls return identical numbers under different row identifiers, which
  * breaks downstream row-name joins. rename to stable lattice_# keys before posting
  ereturn hidden local wdid_cfxmats `cfxmatricestoreturn'
  * record the saveplots() stem so the analytic path can write the <name>_cfx.dta of plotted
  * points: on that path the cfx figures come from marginsplot, and a dose plot mixing at least
  * two estimated levels with omitted ones from the shell's wooldid_cfxplots, mixed call;
  * neither writes the data file. the shell writes it after e() is posted, since the writer reads
  * e(). posted only when there is something to write. the shell is told by c_local (wdsh_cfxan)
  * that THIS call's worker posted analytic cfx matrices, and both of its analytic cfx calls (the
  * draw of a dose plot mixing at least two estimated levels with omitted ones, and the data-file
  * twin) gate on that
  * local, not on e(): e(wdid_cfxsave) survives a worker exit that posts nothing (update) and
  * would re-fire the twin on the previous run's stem
  if "`saveplots'" != "" & "`makecfxplots'" != "" & "`wdrepmode'" == "" & "`bootstrap'`randinf'" == "" & "`cfxmatricestoreturn'" != "" ereturn hidden local wdid_cfxsave "`saveplots'"
  if "`e(wdid_cfxsave)'" != "" & "`saveplotsrep'" != "" ereturn hidden local wdid_cfxrepl replace
  if "`makecfxplots'" != "" & "`wdrepmode'" == "" & "`bootstrap'`randinf'" == "" & "`cfxmatricestoreturn'" != "" c_local wdsh_cfxan 1
  foreach matrix in `cfxmatricestoreturn' {
    wooldid_cfxstripe ``matrix''
    ereturn matrix `matrix' = ``matrix''
  }
  * per-plot metadata for wooldid_cfxplots, indexed by position in e(wdid_cfxmats): the
  * titles the worker composed, the x-axis title option verbatim, and the user's lattice
  * variable the plots ran over: cfxlattice() when given, else a one-word lattice() (empty
  * under an auto lattice, whose tempvar does not outlive the worker)
  if `cfxnp' > 0 {
    forval wdk = 1/`cfxnp' {
      ereturn hidden local wdid_cfxttl`wdk' `"`cfxttl`wdk''"'
      ereturn hidden local wdid_cfxytx`wdk' `"`cfxytx`wdk''"'
    }
    ereturn hidden local wdid_cfxxt `"`cfxxt_meta'"'
    local wdcfxlatvar `cfxlattice'
    if "`wdcfxlatvar'" == "" & wordcount("`lattice'") == 1 local wdcfxlatvar `lattice'
    ereturn hidden local wdid_cfxlatvar "`wdcfxlatvar'"
  }

  * display-state macros consumed by wooldid_display / wooldid_esplots (and by replay).
  * hidden: internal plumbing, not part of the documented e() surface (they still appear
  * to "local m : e(macros)" and so to the test battery). an ereturn local with an empty
  * value creates no macro, so the unconditional lines below are self-gating.
  * the Ibragimov-Muller path names its method in the header the way bootstrap() and randinf()
  * name theirs: under impvalues the reported p-values and intervals are IM quantities, so
  * printing the analytic cluster specification alone would name a variance the reported
  * inference does not use. The cluster specification is kept in the string, because it is
  * what defines the IM groups (wooldid_validate refuses impvalues without cluster())
  ereturn hidden local wdid_vcespec `"`=cond("`impvalues'" != "", "Ibragimov-Muller, cluster(`cluster')", `"`vcespecifier'"')'"'
  ereturn hidden local wdid_poisson "`poisson'"
  ereturn hidden local wdid_contreat "`contreat'"
  ereturn hidden local wdid_sgvar "`subgroups'"
  ereturn hidden local wdid_sglist "`sglist'"
  * the subgroups whose pre-treatment row was withheld, why, and which rows went, written as
  * the sibling of wdid_sgdegen/wdid_sgdegenact - read back by wooldid_display
  * so replay reproduces the caution. the three lists are parallel (the k-th reason and k-th
  * row token belong to the k-th subgroup). reasons: "nocells" (the subgroup realizes no
  * pre-period cells outside the reference period) and "omitted" (it does, but margins marked
  * its level omitted). rows: "all" (every pre-treatment row that subgroup would have had) and
  * "ame" (only the continuous-treatment pre-treatment marginal effect; its pre-treatment att
  * row is present). an ereturn local with an empty value creates no macro, so a run that
  * withheld nothing posts none of the three and the caution cannot fire
  ereturn hidden local wdid_sgnopre "`sgnopre'"
  ereturn hidden local wdid_sgnoprewhy "`sgnoprewhy'"
  ereturn hidden local wdid_sgnoprerow "`sgnoprerow'"
  ereturn hidden local wdid_estimands "`att' `att_it' `att_i' `att_itime'"
  ereturn scalar level = `wdlvl'
  ereturn hidden local wdid_fcol "`fcon'"
  * the realised cell count (missing when the collapse did not run, so "no collapse" and
  * "collapsed to zero cells" cannot be confused) and the skip reason(s)
  if "`fconn'" != "" ereturn hidden scalar wdid_fcncell = `fconn'
  else ereturn hidden scalar wdid_fcncell = .
  ereturn hidden local wdid_fcskip "`fcskip'"
  ereturn hidden local wdid_fcguard "`fcguard'"
  ereturn hidden local wdid_cetype "`contreatelasticitytype'"
  if "`summarystats'" != "" ereturn hidden local wdid_sumstats "summarystats"
  ereturn hidden local wdid_espre "`espre'"
  ereturn hidden local wdid_nptb "`Npre_trebase'"
  ereturn hidden local wdid_nprat "`Npre_rat'"
  ereturn hidden local wdid_wprat "`Wpre_rat'"
  ereturn hidden local wdid_esrel "`esrelativeto'"
  ereturn hidden local wdid_timetrends "`timetrends'"
  ereturn hidden local wdid_fastnose "`fastnose'"
  * replay contract version: bump this when the display contract changes (anything
  * wooldid_display / wooldid_esplots read from e(), or how they interpret it);
  * their gates exact-match this value, so a bump refuses cross-version replays
  ereturn hidden local wdid_replayv "3"


  ********* begin actual result presentation *************
  * the presentation code lives in wooldid_display (non-eclass, reads e() only). it is split
  * into parts so the eclass wooldid_ptp call below stays at worker level (its ereturns
  * would be discarded inside a non-eclass subprogram)
  * deferred display: under bootstrap the shell rewires e() to the bootstrap covariance
  * first and then calls the (e()-driven) display itself - printing here would show analytic
  * inference that is about to be replaced. pretrendtest runs with bootstrap and is split
  * the same way: the two gated ptp calls below run its data half here, and the shell runs
  * the power algebra after the rewiring
  * the realized-degeneracy screen on the subgroup pairwise covariance rewrites e(pwsgs) and
  * the allsgssame scalars, so it must run AFTER they are posted and BEFORE anything
  * displays them. under bootstrap() the observed fit skips it: the shell owns those cells
  * (wooldid_bootjnt). fastnose is named rather than
  * left to the missing-standard-error test because under fastnose those cells are "." by
  * contract
  if "`bootstrap'`randinf'" == "" & "`fastnose'" == "" & wordcount("`sglist'") > 1 wooldid_sgdeg
  * under randinf() the same detection runs on the observed fit and blanks the flagged rows'
  * analytic standard error and the analytic statistic, p-value and interval beside it, in
  * the observed table that e(ri_analytic_pwsgs) keeps; the randomization-inference table shows the
  * blanks as se_ana and, outside ritstat, t_ana, and no caution prints. the
  * pairwise contrasts are rerandomized as coefficient differences, so their randomization inference
  * p-values and intervals, and the equality tests, stand.
  * the replications skip it (`wdrepmode'); under fastnose the level standard errors are
  * missing and it does not run
  if "`randinf'" != "" & "`bootstrap'" == "" & "`fastnose'" == "" & "`wdrepmode'" == "" & wordcount("`sglist'") > 1 wooldid_sgdeg , ri
  if "`bootstrap'`randinf'" == "" wooldid_display , part(1)
  * Roth (2022) pre-trend power diagnostics (compute + display + ereturns live in a
  * subprogram; cap noi so a failure here cannot abort an otherwise-complete run)
  * Roth (2022) pre-trend power diagnostics. Without bootstrap the whole diagnostic
  * runs here. WITH bootstrap only the data-dependent half runs here - it needs `ttre'
  * and `w', which are worker tempvars - and the shell re-enters this program after the
  * bootstrap rewiring so the power algebra reads the BOOTSTRAP e(V_es_*)
  if `ptpcv' cap noi wooldid_ptpcv , m(post) c(`ptpCatt' `ptpCatt_it' `ptpCame' `ptpCame_it')
  if "`pretrendtest'" != "" & "`bootstrap'" == "" cap noi wooldid_ptp , levels(`pretrendtest') esrel(`esrelativeto') dfr(`df_r') tvar(`t') ttrevar(`ttre') ivar(`i') wvar(`w') level(`wdlvl')
  if "`pretrendtest'" != "" & "`bootstrap'" != "" cap noi wooldid_ptp , levels(`pretrendtest') esrel(`esrelativeto') dfr(`df_r') tvar(`t') ttrevar(`ttre') ivar(`i') wvar(`w') hbaronly level(`wdlvl')
  if "`bootstrap'`randinf'" == "" wooldid_display , part(2)
  * the fast-collapse screen's caution (wooldid_fcdeg), observed run only and not on replay. It
  * says much what the subgroup withholding caution in part(2) says, so it is left out when
  * that one printed. Under bootstrap() or randinf() the tables are deferred to the shell and
  * the withholding caution does not print, so it prints here, ahead of them
  if "`fcguard'" == "caution" & "`e(wdid_sgdegenact)'" != "blank" {
    wooldid_lead dis as text "{p 0 4 2}Caution: some subgroup effect estimates seem to have degenerate variance. These estimates, including point estimates, may be numerically unreliable unless you specify nofastcollapse.{p_end}"
    if "`bootstrap'`randinf'" == "" dis as result " "
  }




  ***************************************************************************************************************************
  ********************************************         PRODUCE EVENT STUDY PLOTS       **************************************
  ***************************************************************************************************************************
  * present event study plots if requested; a little complicated because of naming practices in wdidpooled
  * this is also somewhat awkward placement b/c I have this coded to use the wdidpooled matrix
  * this choice is vestigial to a prior program design and is kept here on the principle of not redoing what already works
  * though I should probably redo this someday

  * under bootstrap this call is deferred to the shell, which runs it after wooldid_bootwire.
  * wooldid_esplots reads e(wdidmainresults) and e(wdidsgresults_*), and running it here
  * would read them before the rewiring, giving the figure analytic bands while the table's
  * are bootstrap - the two can disagree about significance. Because esplots reads e() rather
  * than worker tempvars, deferring needs no stash - unlike wooldid_ptp
  if `espre' +`espl' > 0 & "`makeplots'" == "makeplots" & "`bootstrap'`randinf'" == "" {
    local wdesopts
    if "`saveplots'" != "" local wdesopts saveplots(`saveplots')
    wooldid_esplots , `wdesopts' `saveplotsrep' `noplotnote'
  }



  ***************************************************************************************************************************
  ***************************************         CLEAN UP AND EXIT       **************************************
  ***************************************************************************************************************************
  * all result matrices and scalars are shipped to e() above, before the display and plot
  * calls; only cleanup remains here

  if "`verbose'" != "verbose" | "`wdrepmode'" != "" qui est drop `wdfm'
  * clean up after ppmlhdfe. under verbose, retain _ppmlhdfe_d alongside the retained
  * ___wooldidfullmodel. note this alone does not make predict/margins replay work after est
  * restore: the model's regressors (_i, _t, targetflag, and the internal weight) are tempvars
  * that no longer exist at that point - retention just stops closing that door for a future
  * replay feature
  if "`poisson'" == "poisson" & "`verbose'" != "verbose" qui cap drop _ppmlhdfe_d


  * program ends! (a plain run's display has already ended with a blank line; under the
  * engines the progress lines open with their own)




  end


* ============================================================================
* the complete early input gate - every parse-time check and option
* normalization wooldid performs before touching the dataset structure. moved out
* of wooldid_worker (per-program compiled-size ceiling) verbatim and in the original
* order, so multi-error calls report the same first error as before. re-parses `0'
* with a byte-identical copy of the worker's syntax line (test/check_validate_sync.py
* guards the duplication) and returns everything it parses or mutates via c_local.
* NOT in here (hard constraints, all measured): set emptycells (program-scoped, would
* be restored the instant this returns), tempvar creation (dies on return), and the
* update branch (its exit would only leave this subprogram).
cap prog drop wooldid_validate
prog def wooldid_validate
version 16.0

* this line must remain BYTE-IDENTICAL to the worker's syntax line
* nofastcollapse takes no abbreviation: Stata reads nofast as the off form of fast (fastnose),
* so a shortened nofast... could not be told from it. NOPLOTNOTE is written in capitals for the
* same reason: so declared, its local is noplotnote and only the full name is accepted
syntax [varlist(numeric default=none)] [if/] [aw fw pw / ] , [att att_it att_itime att_i CLUSter(varlist numeric) IMPvalues fe(varlist fv) CONTROLs(varlist fv) WOOLControls(string) TIMETRENDs SUBgroups(varname numeric) ESPRElength(integer 0) ESPOSTlength(integer 0) SAVEplots(string) POISson OOStreatedcontrols(integer 0) ESFixedbaseperiod ESRelativeto(integer -1) safety(string) MAKEPlots NOPLOTNOTE MAKECfxplots SUMmarystats HISTogramcohorteffects regtol(integer 9) contreat(varname numeric) CONTREATPoly(int 1) lattice(string) LATTICEIGnoreweights CCNOabsorb CONTREATControls(string) VERbose CFXPLOTTypes(string) cfxlattice(varname) makecfxplotsbysg cfxplotnose CONTREATELASticity CONTREATWithin update PRETRENDtest(numlist) FASTnose NOFASTCOLLAPSE iteffects randinf(string) RIEXact RITstat RISTRata(varname numeric) riprobs(string asis) risave(string) riabs riside(string) SIMULTaneousbands BOOTstrap(string) reps(integer -1) level(real 0) rseed(string) bootdf(string) BOOTCItype(string) bootsave(string)]

  * the file-naming options take <name>[, replace]: each option's local keeps the bare name, as
  * every consumer reads it, and <option>rep holds its replace (wooldid_fnopt)
  if `"`saveplots'"' != "" {
    wooldid_fnopt , opt(saveplots) c(`saveplots')
    local saveplots `"`r(name)'"'
    local saveplotsrep `r(rep)'
  }
  if `"`bootsave'"' != "" {
    wooldid_fnopt , opt(bootsave) c(`bootsave')
    local bootsave `"`r(name)'"'
    local bootsaverep `r(rep)'
  }
  if `"`risave'"' != "" {
    wooldid_fnopt , opt(risave) c(`risave')
    local risave `"`r(name)'"'
    local risaverep `r(rep)'
  }

  * the replication marker: wooldid_worker clears it only after this call returns. In a
  * replication the asserts gated on it below have already passed on the observed run
  local wdvrep "${WOOLDID_REPMODE}"
  * heteroskedasticity-robust standard errors whenever cluster() is not given, in the observed
  * run and in a replication alike (impvalues and randinf() require cluster())
  local robust
  if "`cluster'" == "" local robust robust
* Verify that the packages wooldid requires (reghdfe, ftools, gtools) are installed before doing anything else
* ppmlhdfe is deliberately not checked here: it is only required for poisson estimation and remains optional
  local missingpackages
  if "`wdvrep'" == "" {
    foreach requiredpackage in reghdfe ftools gtools {
      cap which `requiredpackage'
      if _rc != 0 {
        dis as error "{p 0 4 2}Error: wooldid requires the package `requiredpackage', which does not appear to be installed.{p_end}"
        local missingpackages `missingpackages' `requiredpackage'
      }
    }
  }
  if "`missingpackages'" != "" exit 198

  if "`verbose'" == "verbose" wooldid_lead dis as text "{p 0 4 2}Wooldid is processing input in preparation for regression estimation.{p_end}"

  **** Begin a block of checks that command info is correctly specified; error out if not. handle all syntax errors here

  * check that sufficient input is given - note that the error will occur automatically if > 4 is given
  if wordcount("`varlist'") < 4 {
    dis as error "{p 0 4 2}Error: command line input should feature all of y i t ttre; too few variables specified.{p_end}"
    exit 198
  }

  if wordcount("`varlist'") > 4 {
    dis as error "{p 0 4 2}Error: command line input should feature only y i t ttre; too many variables specified.{p_end}"
    exit 198
  }

  *Confirm correct weight usage if using poisson
  if "`weight'" == "aweight" & "`poisson'" == "poisson" {
    dis as error "{p 0 4 2}Error: poisson only accepts pweights, not aweights.{p_end}"
    exit 198
  }

  * check conditions for using im p-values
  if "`impvalues'" != "" & "`cluster'" == "" {
    dis as error "{p 0 4 2}Error: impvalues requires a cluster() variable.{p_end}"
    exit 198
  }

  if "`impvalues'" != "" & wordcount("`cluster'") > 1 {
    dis as error "{p 0 4 2}Error: impvalues does not support multi-way clustering.{p_end}"
    exit 198
  }

  *check conditions for using im p-values - in principle, SG estimates could be computed provided SGs never cross cut clusters, but I have not implemented this
  * NOTE: this gate is LOAD-BEARING for the single-pass subgroup comparison - under
  * impvalues, marginsdof is nose, and a chain `test' after a nose `post' is r(321);
  * do not relax this pairing without also emptying `sgpost' in the SG-comparison blocks
  if "`impvalues'" != "" & "`subgroups'" != "" {
    dis as error "{p 0 4 2}Error: impvalues is not compatible with subgroups.{p_end}"
    exit 198
  }

  * iteffects: under a continuous treatment the cohort-by-period interaction coefficients are
  * intercepts at dose zero, not treatment effects, so the building-block table would be
  * silently meaningless there
  if "`iteffects'" != "" & "`contreat'" != "" {
    dis as error "{p 0 4 2}Error: iteffects is not available with contreat().{p_end}"
    exit 198
  }


  *check conditions for using im p-values - for CFX plots, we have problems similar to with SGs, but even worse
  if "`impvalues'" != "" & "`makecfxplots'" != "" {
    dis as error "{p 0 4 2}Error: impvalues is not compatible with continuous treatment effects plots.{p_end}"
    exit 198
  }

  * pre-trend power diagnostics: validate the request early (checks live in a
  * subprogram - the worker is close to Stata's per-program size ceiling)
  if "`pretrendtest'" != "" wooldid_ptpcheck , levels(`pretrendtest') esf(`esfixedbaseperiod') impv(`impvalues') espre(`esprelength') tt(`timetrends') att(`att') att_it(`att_it') att_i(`att_i') att_itime(`att_itime')


  * verify that if continuous treatment effects plots are requested, we have a lattice over which to produce them
  if "`makecfxplots'" != "" & "`cfxlattice'" == "" & ("`lattice'"=="" ) {
    dis as error  "{p 0 4 2}Error: you requested continuous treatment effects plots, but either didn't specify a cfxlattice variable or a lattice option.{p_end}"
    exit 198
  }

  * oostreatedcontrols determines whether or not units treated after the end of the sample window are allowed to contribute to pre-treatment horizons;
  * cancel estimation if you specify a negative value here (corresponding with a within window treatment)
  if `oostreatedcontrols' < 0 {
    dis as error  "{p 0 4 2}Error: oostreatedcontrols() may not be a negative integer.{p_end}"
    exit 198
  }


  * woolcontrols(varlist [, noabsorb]): the varlist is numeric (Stata's own error refuses
  * factor-variable and time-series notation, which keeps the cell collapse exact) and comes
  * back unabbreviated, each name once, in `woolcontrols'; the suboption, typed in full, comes
  * back in `woolcabs'
  local woolcabs
  if `"`woolcontrols'"' != "" {
    wooldid_wcopt , c(`woolcontrols')
    local woolcontrols `r(varlist)'
    local woolcabs `r(mode)'
  }
  * the continuous treatment variable may not be a woolcontrols() control: its cell slopes
  * would duplicate the cell dose slopes. Both names are unabbreviated here, so an
  * abbreviation is caught; a renamed copy of the dose is not
  if "`contreat'" != "" & `: list contreat in woolcontrols' {
    dis as error "{p 0 4 2}Error: the continuous treatment variable `contreat' cannot also be specified in woolcontrols().{p_end}"
    exit 198
  }

  * extract information about requested continuous treatment and error out if the user misspecified the information
  if "`lattice'" != "" & wordcount("`lattice'") != 1 {
    if wordcount("`lattice'") >= 3  {
      dis as error  "{p 0 4 2}Error: lattice incorrectly specified; requires 2 arguments or a pre-made lattice variable.{p_end}"
      exit 198
    }

    local latticenum = word("`lattice'",2)
    * validate by VALUE, not spelling: every downstream quantile engine accepts
    * integer-valued spellings like 02, +2, 2.0, and 1e2, so a confirm-integer-number
    * spelling check would reject inputs that work; conversely gquantiles silently
    * remaps nquantiles <= 0 to its default (and forval builds a degenerate no-op
    * lattice), so 0/negatives must be caught here by value. missing-evaluating
    * tokens fail confirm number or the mod() test (mod(., 1) != 0 is true)
    cap confirm number `latticenum'
    if _rc != 0 {
      dis as error "{p 0 4 2}Error: lattice incorrectly specified; lattice() requires a valid lattice type and an integer number of quantiles, or a pre-made lattice variable.{p_end}"
      exit 198
    }
    if mod(`latticenum',1) != 0 {
      dis as error "{p 0 4 2}Error: lattice incorrectly specified; lattice() requires a valid lattice type and an integer number of quantiles, or a pre-made lattice variable.{p_end}"
      exit 198
    }
    if `latticenum' <= 1 {
      dis as error "{p 0 4 2}Error: latticenum must be {bind:> 1}.{p_end}"
      exit 198
    }

    local latticetype = word("`lattice'",1)
    if inlist("`latticetype'","all","baseTreated","baseTreatedPost","baseTreatedPre", "baseTreatedRef") == 0 & inlist("`latticetype'","byCohort","byTime","byCohortByTime","byTreated","byTreatedByTime","byTtre","byTtreByTime") == 0{
      dis as error  "{p 0 4 2}Error: `latticetype' is not a valid lattice type.{p_end}"
      exit 198
    }
  }

  * extract contreatcontrol type and error out if misspecified
  if "`contreatcontrols'" != "" {
    foreach word in `contreatcontrols' {
      if inlist("`word'",  "byTreated", "byTtre", "byCohort", "byTime") == 0 & inlist("`word'","basic","untreatedZero") == 0 {
        dis as error  "{p 0 4 2}Error: `word' is not a valid continuous treatment control type.{p_end}"
        exit 198
      }
    }
    if strpos("`contreatcontrols'","untreatedZero") != 0 & wordcount("`contreatcontrols'") > 1 {
      dis as error "{p 0 4 2}Error: untreatedZero cannot be paired with other control types.{p_end}"
      exit 198
    }
  }

  * error out if no contreatcontrol type is specified in a continuous treatment scenario
  if "`contreatcontrols'" == "" & "`contreat'" != "" {
    dis as error "{p 0 4 2}Error: contreatcontrols type not specified; you must specify this - substantive judgement is required.{p_end}"
    exit 198
  }

  * error out if you request continuous treatment controls w/o a continuous treatment variable
  if "`contreatcontrols'" != "" & "`contreat'" == "" {
    dis as error "{p 0 4 2}Error: you cannot request continuous treatment controls without specifying a continuous treatment variable.{p_end}"
    exit 198
  }

  * error out if a lattice is requested without a continuous treatment - the lattice-construction
  * code all sits inside the contreat block, so the option would otherwise be silently ignored
  if "`lattice'" != "" & "`contreat'" == "" {
    dis as error "{p 0 4 2}Error: lattice() has no effect without contreat().{p_end}"
    exit 198
  }
  * and contreatelasticity, which only sets the dose operator of the margins calls: without a
  * dose it would change no number and still relabel the results heading
  if "`contreatelasticity'" != "" & "`contreat'" == "" {
    dis as error "{p 0 4 2}Error: contreatelasticity has no effect without contreat().{p_end}"
    exit 198
  }

  * issue warnings pertaining to cfxplot types
  * resolve the effective safety() value before any message keyed on it prints. contreatwithin
  * with contreat() relaxes safety further down; resolving it there would let the caution below
  * announce a refusal that the relaxation then overturns, so the run would print "will not
  * produce these plots" and produce them. the user's own value is kept as `safetyuser' for the
  * checks that must see what was typed
  local safetyuser `safety'
  if "`contreatwithin'" == "contreatwithin" & "`contreat'" != "" local safety off
  if "`makecfxplots'" != "" & ("`att_it'" == "att_it" | "`att_itime'" == "att_itime" | "`att_i'" == "att_i" )   {
    if "`safety'" == "off" {
      wooldid_lead dis as text "{p 0 4 2}Caution: interpretation of continuous treatment effects plots for estimands other than the ATT is difficult unless i-t cells (and sometimes cohorts i) are wholly contained within lattice bins.{p_end}"
    }
    else{
      wooldid_lead dis as text "{p 0 4 2}Caution: interpretation of continuous treatment effects plots for estimands other than the ATT is difficult unless i-t cells (and sometimes cohorts i) are wholly contained within lattice bins.{p_end}"
      dis as text "{p 0 4 2}As such, wooldid will not produce these plots unless you specify safety(off).{p_end}"
    }
  }

  if `esprelength' < 0 {
    dis as error "{p 0 4 2}Error: cannot accept negative values of esprelength.{p_end}"
    exit 198
  }

  * this implements a hack for estimability check failures in certain special cases
  if `espostlength' < 0  {
    if `espostlength' != -999  {
      dis as error "{p 0 4 2}Error: cannot accept negative values of espostlength.{p_end}"
      exit 198
    }
    local espostlength 0
    local esposttrip no
  }

  if "`subgroups'" != "" &   `esprelength' > 0  & `espostlength' == 0 & "`esposttrip'" == "" {
    local espostlength 1
    * the line above raises the estimand window - the run reports a post-treatment horizon the
    * user did not ask for - so the change and the way to override it are announced whatever
    * safety() says: a silent change to what is being estimated is not a safety check.
    wooldid_lead dis as text "{p 0 4 2}Caution: espostlength set to 1 due to use of subgroups in conjunction with {bind:esprelength > 0}.{p_end}"
    dis as text "{p 0 4 2}Specify espostlength(-999) to override this issue.{p_end}"
  }



  ******** parsing for specification errors complete, begin processing input on other dimensions, setting defaults, etc. handle errors that aren't purely syntax here

  ******* process the raw inputs

  * extract y, i, t, and ttre from the main variable list
  local y = word("`varlist'",1)
  local i = word("`varlist'",2)
  local t = word("`varlist'",3)
  local ttre_asgiven = word("`varlist'",4)

  * randomization-inference screens. deep checks live in the subprogram
  * (wooldid_rictl) to conserve this program's compiled-size headroom
  if "`randinf'" == "" {
    local ristray
    if "`riexact'" != "" local ristray `ristray' riexact
    if "`ritstat'" != "" local ristray `ristray' ritstat
    if "`ristrata'" != "" local ristray `ristray' ristrata()
    if `"`riprobs'"' != "" local ristray `ristray' riprobs()
    if "`risave'" != "" local ristray `ristray' risave()
    if "`riabs'" != "" local ristray `ristray' riabs
    if "`riside'" != "" local ristray `ristray' riside()
    if "`ristray'" != "" {
      dis as error "{p 0 4 2}Error: `ristray' require(s) the randinf() option.{p_end}"
      exit 198
    }
  }
  * a simultaneous band is a confidence band. Only randomization-inference quantities are
  * shown under randinf(), so posting an analytic band under a randomization-inference header is
  * refused rather than silently dropped
  if "`randinf'" != "" & "`simultaneousbands'" != "" {
    dis as error "{p 0 4 2}Error: simultaneousbands is not available under randinf().{p_end}"
    exit 198
  }

  * under ritstat each plot cell is studentized by its own standard error, in the observed run
  * and in every replication, so cfxplotnose would leave every cell without inference: it is
  * dropped here, which reaches both the observed run and the replication option string the
  * shell builds from these returned locals
  if "`randinf'" != "" & "`ritstat'" != "" & "`makecfxplots'" != "" & "`cfxplotnose'" != "" {
    local cfxplotnose
    wooldid_lead dis as text "{p 0 4 2}Caution: cfxplotnose was dropped; ritstat needs the plot cells' standard errors.{p_end}"
  }
  * both screens get the user's own safety() value: rictl is handed si(`safetyuser') here
  * and bootctl below si(`safetyinput'), a copy of it, never the working `safety', which is
  * rewritten to off above when contreatwithin is combined with contreat(). rictl refuses
  * contreatwithin at its top, so today the two values cannot differ on a run that reaches its
  * subgroup screens; the user's value keeps the cell-containment and unit-splitting screens at
  * error 459 if that refusal is ever lifted, rather than silently downgrading them to a
  * caution - the failure the safetyinput split exists to prevent
  if "`randinf'" != "" {
    cap noi wooldid_rictl , randinf(`randinf') reps(`reps') `riexact' clus(`cluster') ttrevar(`ttre_asgiven') absp(`riabs') side(`riside') ristrata(`ristrata') riprobs(`riprobs') impv(`impvalues') cw(`contreatwithin') ts(`ritstat') fn(`fastnose') cc(`contreatcontrols') ifr(`if') ptp(`pretrendtest') sg(`subgroups') ivar(`i') tvar(`t') si(`safetyuser') psave(`risave') level(`level') oostreatedcontrols(`oostreatedcontrols') lt(`latticetype') mcfx(`makecfxplots') cfxl(`cfxlattice') `risaverep'
    if _rc != 0 exit _rc   // exit, not error - the cap noi above already printed it
    * drop fastnose under ritstat, which wooldid_rictl has just said ignore it.
    * Cleared here, ahead of the fast-mode gates below, so the observed run computes its
    * standard errors and the replication option string the shell rebuilds from these locals
    * carries no fastnose. Without it a typed fastnose stands: the observed run computes no
    * standard errors
    if "`fastnose'" != "" & "`ritstat'" != "" local fastnose
  }

  * capture the user's own safety() input, unaffected by the contreatwithin relaxation
  * resolved earlier; the identifying-assumption checks gate on this copy so an internal
  * relaxation does not silently disable them
  local safetyinput `safetyuser'

  * bootstrap-SE screens; deep checks live in the subprogram (wooldid_bootctl)
  * to conserve this program's compiled-size headroom. called UNCONDITIONALLY: with
  * bootstrap() absent it enforces the stray-companion screen and exits. si() carries the
  * user's own safety() value, which silences the ignored-fastnose caution
  cap noi wooldid_bootctl , bootstrap(`bootstrap') reps(`reps') level(`level') rseed(`rseed') sb(`simultaneousbands') bootdf(`bootdf') bdisp(`bootcitype') bsave(`bootsave') randinf(`randinf') impv(`impvalues') fn(`fastnose') attit(`att_it') atti(`att_i') attitime(`att_itime') si(`safetyinput') clus(`cluster') ifr(`if') `bootsaverep'
  if _rc != 0 exit _rc   // exit, not error - the cap noi above already printed it (the shell-header rule)

  * drop fastnose under bootstrap(). wooldid_bootctl has just said it is ignored (unless
  * safety(off)); clearing it here is what makes it
  * ignored, since the observed run then takes the ordinary bootstrap path rather than fast
  * mode. bootctl cannot do this itself - it is a validation program and posts no c_local.
  if "`bootstrap'" != "" & "`fastnose'" != "" local fastnose

  * an omitted reps() (-1) is 100 replications under either engine; under riexact the count
  * is the number of possible assignments and reps() stays -1
  if `reps' == -1 & ("`bootstrap'" != "" | ("`randinf'" != "" & "`riexact'" == "")) local reps 100

  * register verbose retention with the shell's error-path cleanup epilogue (top of this
  * file): under verbose, ___wooldidfullmodel (and _ppmlhdfe_d under poisson) are
  * documented as retained for inspection - on failed runs as well
  if "`verbose'" == "verbose" global WOOLDID_CLEANUP $WOOLDID_CLEANUP keep

  * the input-validity asserts below respect the user's if() restriction, mirroring the
  * estimation sample construction exactly: the sample keeps rows where the if expression
  * evaluates to 1 (gen ifvar = `if' further down), so the asserts test (`if') == 1 --
  * identical row selection for any expression shape, including bare flag variables with
  * nonzero or missing values, which a plain if-qualifier would wrongly include. empty when
  * no if() is given, leaving the asserts running over the full dataset exactly as before
  local ifassert
  if `"`if'"' != "" local ifassert if (`if') == 1

  * the integer gate on i, t and ttre and the i-positivity screen run from wooldid_worker,
  * right after the markout, as the negative-subgroup screen does: here they could only see
  * the if() domain, and would refuse an invalid code confined to rows the markout drops (a
  * missing outcome, a missing control) that safety(off) or an explicit "if y < ." runs on
  * the same sample.

  * if poisson, check that y is not negative
  if "`poisson'" != "" & "`wdvrep'" == "" {
    cap assert `y' >= 0 `ifassert'
    if _rc != 0 {
      dis as error "{p 0 4 2}Error: the outcome variable contains negative values; this is not allowed with poisson.{p_end}"
      exit 411
    }
  }


  ****** process other aspects of the command syntax

  * the margins operator for the dose: dyex under contreatelasticity, dydx otherwise
  local contreatelasticitytype = cond("`contreatelasticity'" != "", "dyex", "dydx")

  * ---- the reporting operators wooldid can be asked for --------------------------------
  * The binary treatment effect is always margins' dydx of the linear index, and
  * the dose operator is dydx, or dyex under contreatelasticity. Both are plain marginal effects on
  * a scale where the absorbed-effect term cancels identically, so no ey* operator reaches
  * margins anywhere in wooldid, and none should be introduced: an ey* request makes margins
  * divide by, or exponentiate, a prediction whose absorbed part lives outside e(b) on the
  * poisson path, so the delta-method variance is built from a Jacobian with no rows for the
  * fixed effects. Under poisson the operators that are offered are already the elasticity
  * family in any case - dydx(xb) is the semi-elasticity of E[y] and dyex(xb) is the
  * elasticity.

  * ---- fast-collapse gate -------------------------------------------------------------
  * The collapse hands margins one row per (_i,_t,targetflag) cell. That is exact only
  * while the treatment derivative is constant within the cell, i.e. while no model term
  * interacts targetflag with something that varies inside a cell and the reported
  * quantity is a plain marginal effect on a scale linear in the coefficients.
  *
  * It is on by default whenever the request permits it:
  *   nofastcollapse             -> never collapse, and say nothing: the user turned it off
  *   ineligible                 -> skip, silently: e(wdid_fcskip) names the option responsible
  *   otherwise                  -> collapse
  * The skip is never an error and prints nothing: an ordinary contreat() run must not start
  * erroring, and a caution would only tell the user that an option they typed made the run
  * slower. `fcon'
  * is the realized decision; the worker consumes it and records it in e(wdid_fcol).
  * `fcskip' names the skip reason(s) for e(wdid_fcskip) and the verbose line.
  * subgroups() is not on this list: the subgroup reads are exact under the collapse except
  * in a numerically singular VCE direction, where the exact zero they branch on is
  * rounding residue. The worker screens each subgroup margins call for that
  * (wooldid_fcdeg) and prints one caution when it fires; the run stays collapsed.
  local fcbad
  * contreat() itself is eligible: every collapsible read is linear in the dose inside a cell
  * (dydx(targetflag) = delta_g + beta_g*x, dydx(contreat) = beta_g, dyex = beta_g*x), so a
  * summed weight and a weighted mean reproduce it exactly. what is refused is the reads that
  * are NOT linear in the dose. lattice() and makecfxplots are not on the list: they split a
  * cell on a dose bin, and the worker puts that bin in the cell key
  if "`contreat'" != "" {
    if `contreatpoly' > 1                                                       local fcbad `fcbad' contreatpoly(>1)
    * neither elasticity form is on this list: dydx and dyex (contreatelasticity) are
    * linear in the dose inside a cell, and dyex takes the analytic predict(xb) form under
    * poisson too, where the collapse reproduces the full-data ame rows to 6.3e-16.
    * the treatment variable inside a user control term (controls(c.dose#c.x) and the like)
    * makes the dose derivative vary within a cell on a variable the collapse does not average
    local fcctrl `"`controls' `fe'"'
    foreach tok in "#" "(" ")" "," {
      local fcctrl = subinstr(`"`fcctrl'"', "`tok'", " ", .)
    }
    local fcctrlhit 0
    foreach w of local fcctrl {
      * a Stata variable name cannot contain a dot, so whatever follows the LAST dot is the
      * name and everything before it is operator notation - c.dose, 2.dose, L.dose and the
      * stacked c.L.dose all reduce to dose, where stripping a single prefix left L.dose and
      * missed the gate
      local w2 = substr("`w'", strrpos("`w'", ".") + 1, .)
      if "`w2'" == "" continue
      * controls() and fe() are varlists, so Stata has already unabbreviated them by the time
      * we see them; each token is expanded all the same and the treatment variable looked for
      * in what it expands to. woolcontrols() is not scanned: wooldid_validate refuses the
      * dose there
      cap unab fcw : `w2'
      if _rc == 0 {
        if `: list posof "`contreat'" in fcw' local fcctrlhit 1
      }
      else if "`w2'" == "`contreat'" local fcctrlhit 1
    }
    if `fcctrlhit' local fcbad `fcbad' contreat-in-controls
  }
  local fcon 0
  local fcskip `fcbad'
  if "`nofastcollapse'" == "" & "`fcbad'" == "" local fcon 1
  * No message is printed here (see above). Why each ineligible request rules the collapse
  * out: contreatpoly() above 1 makes the effect a polynomial in the dose, which the cell mean
  * does not reproduce (contreat() itself is eligible: the collapse carries the cell's weighted
  * mean of the dose, and woolcontrols() is too: it carries each x' the same way);
  * contreat-in-controls puts the dose inside controls() or fe(), so the dose
  * derivative varies inside the cell on a variable the collapse does not average (measured:
  * the ame rows move by up to 0.6 percent while the att rows stay exact). The run
  * then evaluates on the full data and gives exactly what nofastcollapse gives. The reason
  * reaches the user two ways: e(wdid_fcskip), and under verbose the worker's line
  * "Wooldid is evaluating the margins calls on the full data: the default cell collapse
  * does not apply with ...".

  * do some light processing of the "number of pre-treatment coefs" input - it needs some adjustment when esfixedbaseperiod is used since the period normalized to 0 could fall within your range of requested coefs
  * preserve the user's raw esprelength for rep-line reconstruction. the
  * normalization below is RE-APPLIED whenever a nested rep re-parses, so embedding the
  * mutated value in a rep command line widens the window once per nesting level
  * (measured: user 3 -> c_local 4 -> rep re-parse 5). rep builders emit this raw copy.
  local esprelengthraw = `esprelength'
  if "`esfixedbaseperiod'" == "esfixedbaseperiod" &   `esprelength' > 0  {
    if abs(`esrelativeto') <= `esprelength' local ++esprelength
    * this is needed b/c we arent counting the reference period coef as a coef
  }

  * what type of results do we want estimated  - if nothing specified, default estimand to att
  if "`att'" == "" & "" == "`att_it'" & "" == "`att_itime'" & "" == "`att_i'" {
    local att att
  }

  * handle contreatwithin - indicator to use only within variation
  * crash if probably illegitimate contreatcontrols are specified
  * also, set safety to off
  if "`contreatwithin'" == "contreatwithin" & "`contreat'" != "" {
    if strpos("`contreatcontrols'","byTime") != 0  {
      if "`safetyuser'" == "off" wooldid_lead dis as text "{p 0 4 2}Caution: contreatwithin is specified in conjunction with the byTime contreatcontrol type, a probably invalid combination.{p_end}"
      if "`safetyuser'" != "off" dis as error "{p 0 4 2}Error: contreatwithin is specified with the byTime contreatcontrol type.{p_end}"
      if "`safetyuser'" != "off" {
        dis as error "{p 0 4 2}To proceed anyway in a new estimation run, manually set safety(off) before proceeding.{p_end}"
        exit 198
      }
    }
    * safety was already relaxed above, where the effective value is resolved before any message
    * keys on it. The relaxation is required because contreatwithin intentionally makes the base
    * effects irrelevant
  }


  * process cfxplottypes
  * note that the tests here on what cfxplottypes are allowed are kinda weak in that you can request impractical relative periods (relyrs) and such, but better than no checks
  if "`makecfxplots'" != "" {
    local cfxpost 0
    local cfxpre 0
    local cfxrelyrlist
    if "`cfxplottypes'" == "" local cfxplottypes post
    * exact-token parse. substring matching would accept garbage tokens
    * (postpost counted as post, 2post2 read as 2 2), and fractional numeric entries would fall
    * through both cap'd window filters silently (rc 0, no plot, no message). keywords are
    * matched exactly per token; numeric tokens must be non-missing integers, loudly.
    foreach item in `cfxplottypes' {
      if "`item'" == "post" {
        local cfxpost 1
        continue
      }
      if "`item'" == "pre" {
        * without esf or pre-periods, pre is dropped (documented precondition in the sthlp)
        if "`esfixedbaseperiod'" == "esfixedbaseperiod" | `esprelength' > 0 local cfxpre 1
        continue
      }
      * remaining entries must be numeric: a stray token would otherwise be evaluated as a
      * variable reference below -- crashing with an unexplained r(111) if no such variable
      * exists, or silently injecting the variable into the plot list if one does (stata
      * does not short-circuit |, so the reference-period comparison always runs)
      cap confirm number `item'
      if _rc != 0 {
        dis as error "{p 0 4 2}Error: cfxplottypes() contains an unrecognized type: `item'{p_end}"
        dis as error "{p 0 4 2}Valid cfxplottypes() entries are post, pre, and/or integers specifying relative time periods.{p_end}"
        exit 198
      }
      * a leading + is a natural way to write positive relative years (+2, matching -2), but
      * the raw token is later embedded in matrix names, where + is an invalid character;
      * strip it so +2 means 2 (and the post-loop dedup then also collapses +2 with 2)
      if substr("`item'",1,1) == "+" local item = substr("`item'",2,.)
      if `item' >= . | int(`item') != `item' {
        dis as error "{p 0 4 2}Error: cfxplottypes() contains a missing or non-integer type: `item'{p_end}"
        dis as error "{p 0 4 2}Valid cfxplottypes() entries are post, pre, and/or integers specifying relative time periods.{p_end}"
        exit 198
      }
      if "`esfixedbaseperiod'" == "" | `item' != `esrelativeto' {
        if `item' >= 0 & (`item' <= `espostlength' | "`esfixedbaseperiod'" == "esfixedbaseperiod") local cfxrelyrlist `cfxrelyrlist' `item'
        if `item' < 0 & (abs(`item') <= `esprelength' | "`esfixedbaseperiod'" == "esfixedbaseperiod") local cfxrelyrlist `cfxrelyrlist' `item'
      }
    }
    * a repeated relyr entry would build the same result matrix twice; the final ereturn loop
    * moves (not copies) each matrix, so the duplicate's second pass dies r(111). list uniq
    * preserves first-occurrence order, so duplicate-free input is untouched
    local cfxrelyrlist : list uniq cfxrelyrlist
  }


  * weight-sign screen: the worker's `w' is its own tempvar when no weights are
  * given (identically 1, making the assert vacuous there), so screen the user's
  * weight expression directly instead
  local w `exp'
  * gate on safetyinput, not safety: contreatwithin's internal safety-off overwrite sits
  * upstream, so gating on `safety' would skip this screen entirely and contreatwithin plus a
  * negative weight would run rc 0 with no message. an explicit user safety(off) still bypasses
  if  "`safetyinput'" != "off" & "`w'" != "" & "`wdvrep'" == "" {
    cap assert `w' >= 0 `ifassert'
    if _rc != 0 {
      dis as error  "{p 0 4 2}Error: weights must not be negative.{p_end}"
      exit 411
    }
  }

  * the negative-subgroup screen runs in the worker (beside the integer
  * screen) so it sees the estimation-aware domain (ifstatement folds markout;
  * internal ttre < . spans exactly the rows any over(subgroups) subpop can consume).
  * a check on the raw if-domain here would falsely reject runs whose only negative
  * values sit on deterministically-discarded rows (e.g. missing outcomes).

  * ---- early screens for inputs that otherwise fail late with opaque messages or are ----
  * ---- silently mis-handled. placed after the checks above, which fixes which error a ----
  * ---- multi-error call reports first. ----

  * makecfxplots without a continuous treatment was a silent no-op: the whole cfx
  * production block is gated on contreat(), so makecfxplots + cfxlattice() alone
  * returned rc 0 with no plots and no message
  if "`makecfxplots'" != "" & "`contreat'" == "" {
    dis as error "{p 0 4 2}Error: makecfxplots requires a continuous treatment.{p_end}"
    exit 198
  }

  * validate a one-token lattice(): otherwise a forgotten quantile count surfaces as a bare
  * "variable all not found" r(111), and bad variable contents survive to the regression
  * stage. variable lookup runs first, so a genuine variable that happens to share a
  * lattice-type name still wins
  if "`lattice'" != "" & wordcount("`lattice'") == 1 {
    cap confirm numeric variable `lattice'
    if _rc != 0 {
      local wdvlatone = strlower("`lattice'")
      if inlist("`wdvlatone'","all","basetreated","basetreatedpost","basetreatedpre","basetreatedref") | inlist("`wdvlatone'","bycohort","bytime","bycohortbytime","bytreated","bytreatedbytime","byttre","byttrebytime") {
        dis as error "{p 0 4 2}Error: lattice(`lattice') specifies a lattice type without a quantile count.{p_end}"
        exit 198
      }
      dis as error "{p 0 4 2}Error: lattice() must contain either an existing numeric variable or a lattice type followed by a quantile count.{p_end}"
      exit 198
    }
    * gate on safetyinput (the user's own safety() setting, captured before the contreatwithin
    * block relaxes `safety'), matching the onset checks: an internal relaxation must not
    * silently disable a data-integrity screen
    if "`safetyinput'" != "off" & "`wdvrep'" == "" {
      cap assert (`lattice' >= 0 & int(`lattice') == `lattice') | `lattice' >= . `ifassert'
      if _rc != 0 {
        dis as error "{p 0 4 2}Error: the lattice() variable must contain only non-negative integers.{p_end}"
        exit 411
      }
    }
  }

  * cfxlattice() content screens: margins over() accepts only non-negative integers, and bad
  * contents otherwise die late at the margins/regression stage with generic messages. worse,
  * margins silently drops missing-cfxlattice rows and wooldid calls margins quietly, so the
  * omitted-observations note never reaches the user - rc 0 with materially different cfx
  * results - hence the missing-values caution
  if "`cfxlattice'" != "" & "`makecfxplots'" == "" {
    * inert option: without makecfxplots the variable is never passed to margins, and
    * such calls ran fine before these screens existed - caution, do not error
    wooldid_lead dis as text "{p 0 4 2}Caution: cfxlattice() has no effect without makecfxplots.{p_end}"
  }
  if "`cfxlattice'" != "" & "`makecfxplots'" != "" {
    cap confirm numeric variable `cfxlattice'
    if _rc != 0 {
      dis as error "{p 0 4 2}Error: cfxlattice() must specify a numeric variable.{p_end}"
      exit 198
    }
    if "`safetyinput'" != "off" {
      * both screens tolerate rows with a missing recorded onset - every
      * executed CFX subpop requires internal ttre != . (never-treated rows feed no plot),
      * so values there can neither crash margins nor silently shift a plotted average.
      cap assert (`cfxlattice' >= 0 & int(`cfxlattice') == `cfxlattice') | `cfxlattice' >= . | `ttre_asgiven' >= . `ifassert'
      if _rc != 0 {
        dis as error "{p 0 4 2}Error: the cfxlattice() variable must contain only non-negative integers.{p_end}"
        exit 411
      }
      local wdvcfxmiss `cfxlattice' >= . & `ttre_asgiven' < .
      if `"`if'"' != "" local wdvcfxmiss (`wdvcfxmiss') & ((`if') == 1)
      if "`wdvrep'" == "" {
        qui count if `wdvcfxmiss'
        if r(N) > 0 wooldid_lead dis as text "{p 0 4 2}Caution: the cfxlattice() variable is missing on `r(N)' observation(s) with a nonmissing treatment onset; all continuous treatment plots produced exclude these observations.{p_end}"
      }
    }
  }

  * esrelativeto() without esfixedbaseperiod was silently ignored (output is identical
  * with and without it)
  if `esrelativeto' != -1 & "`esfixedbaseperiod'" == "" {
    wooldid_lead dis as text "{p 0 4 2}Caution: esrelativeto() has no effect without esfixedbaseperiod.{p_end}"
  }

  * ---- fast (no-SE) mode gates ----
  * placed last so no pre-existing check's position (and so no multi-error call's first
  * message) moves. fastnose runs every margins call with nose: point estimates only.
  * everything downstream that needs a variance is therefore unavailable and is refused
  * here rather than silently degraded.
  if "`fastnose'" != "" {
    * impvalues already sets marginsdof to nose on its own account and passes nose on every
    * one of its own margins calls, so fastnose is ignored: the option is CLEARED rather than
    * carried, with a caution unless the user typed safety(off). Letting it stand would expose
    * an impvalues run to fast mode's other effects (the skipped zero-variance and
    * identical-SE screens, the b-only event-study capture), which have never been exercised
    * together with impvalues; clearing keeps the run byte-identical to a plain impvalues run.
    * The remaining gate in this block is unreachable under impvalues (pretrendtest is
    * refused alongside impvalues elsewhere), so falling through it is inert.
    if "`impvalues'" != "" {
      if "`safetyuser'" != "off" wooldid_lead dis as text "{p 0 4 2}Caution: fastnose ignored with impvalues.{p_end}"
      local fastnose
    }
    if "`pretrendtest'" != "" {
      dis as error "{p 0 4 2}Error: fastnose is not compatible with pretrendtest().{p_end}"
      exit 198
    }
  }

  * ---- option-domain screens ----
  * each closes a silent-accept path: these inputs would otherwise run rc 0 with silently
  * different semantics than requested.
  * contreatwithin without contreat() would be silently ignored, and would also disable the
  * worker's binary-design estimability checks, which gate on the bare flag
  if "`contreatwithin'" != "" & "`contreat'" == "" {
    dis as error "{p 0 4 2}Error: you cannot request contreatwithin without specifying a continuous treatment variable via contreat().{p_end}"
    exit 198
  }
  * syntax's int type rejects fractions and missing but admits 0 and negatives, so the
  * domain is checked here
  if `contreatpoly' < 1 {
    dis as error "{p 0 4 2}Error: contreatpoly() must be a positive integer.{p_end}"
    exit 198
  }
  * tested on the raw user value (safetyinput): contreat+contreatwithin rewrites the
  * working copy to off above, which would mask an invalid user token here
  if "`safetyinput'" != "" & !inlist("`safetyinput'", "on", "off") {
    dis as error "{p 0 4 2}Error: safety() must be 'on' or 'off'.{p_end}"
    exit 198
  }
  * under esfixedbaseperiod the reference period must lie strictly before onset, so an
  * esrelativeto() above -1 is an error rather than a silent clamp to -1
  if "`esfixedbaseperiod'" != "" & `esrelativeto' > -1 {
    dis as error "{p 0 4 2}Error: esrelativeto() must be a negative integer.{p_end}"
    exit 198
  }

  * ---- return the parsed options and every derived/normalized local to the worker ----
  * blanket-by-construction: every option the syntax line defines is listed (plus the
  * derived locals below), so a future edit that mutates one more local here cannot
  * silently strand the worker on the stale syntax-parsed value. varlist/if/weight/exp
  * are excluded: the worker's own syntax call already parsed them identically and this
  * subprogram never alters them.
  * an unspecified level() means c(level), and it is resolved once here so that every
  * consumer sees one number - the analytic tables and the bootstrap()/randinf() engine
  * rewirings alike, so `set level 90' cannot leave lb90 columns holding 95% intervals
  if `level' == 0 local level = c(level)
  * level() domain refusal. it must sit before the canonicalization below: after it the check
  * would read the already-collapsed text (strofreal(95.000000001,"%9.0g") is literally "95")
  * and be inert.
  * the tolerance is measured, not guessed: over all 9000 legal two-decimal levels the worst
  * |L*100 - round(L*100)| is 1.819e-12 through c(level) and 9.095e-13 through the literal, so
  * 1e-9 clears every legal value by three orders of magnitude while still refusing
  * level(95.000000001), whose deviation is 1e-7. the range clauses carry the same tolerance as
  * the decimal clause; without it they would refuse legal boundary values for the same reason
  if `level' < 10 - 1e-9 | `level' > 99.99 + 1e-9 | abs(`level'*100 - round(`level'*100)) > 1e-9 {
    dis as error "{p 0 4 2}Error: level() must be between 10 and 99.99, with up to two digits after the decimal point.{p_end}"
    exit 198
  }
  * LEVEL: canonicalize to the two-decimal text `set level' parses. Both sources render a
  * double at 16 significant digits: syntax level(real 0) turns level(99.9) into
  * 99.90000000000001, and = c(level) is worse, because `set level' stores some levels one ulp
  * off the nearest double (32.22 -> +1.01c28f5c28f5dX+005), so the text carries digits the
  * value never had. `set level' then refuses it ("level() can have at most two digits after
  * the decimal point") for 1152 of the 9000 legal levels asked for with level(), and 1768 of
  * them taken from the session setting. %9.0g renders every legal level (10.00-99.99, at most
  * four significant digits) exactly and round-trips through `set level' bit-identically on all
  * 9000 (measured); where the 16-digit text was accepted it is byte-identical to this one, so
  * no level that works today changes value. Not a new convention: wdlvltxt in the worker
  * already builds the lb92p5 column names with %9.0g, which is why those were always right
  * while the `set level' beside them was wrong.
  local level = strofreal(`level', "%9.0g")
  foreach wdv_ret in att att_it att_itime att_i cluster robust impvalues fe controls woolcontrols woolcabs timetrends subgroups esprelength espostlength saveplots poisson oostreatedcontrols esfixedbaseperiod esrelativeto safety makeplots noplotnote makecfxplots summarystats histogramcohorteffects regtol contreat contreatpoly lattice latticeignoreweights ccnoabsorb contreatcontrols verbose cfxplottypes cfxlattice makecfxplotsbysg cfxplotnose contreatelasticitytype contreatelasticity contreatwithin saveplotsrep bootsaverep risaverep update pretrendtest fastnose nofastcollapse fcon fcskip iteffects randinf riexact ritstat ristrata riprobs risave riabs riside simultaneousbands y i t ttre_asgiven safetyinput latticenum latticetype esposttrip cfxpost cfxpre cfxrelyrlist bootstrap reps level rseed bootdf bootcitype bootsave esprelengthraw {
    c_local `wdv_ret' `"``wdv_ret''"'
  }

end

* woolcontrols()'s content, varlist [, noabsorb]: r(varlist) is the varlist as syntax returns it
* (numeric, unabbreviated; factor-variable and time-series notation are refused by Stata's own
* error) with a repeated name kept once, at its first place, r(mode) the suboption, typed in
* full. Parsed here rather than in wooldid_validate, whose own varlist and options a second
* syntax call would overwrite
cap prog drop wooldid_wcopt
prog def wooldid_wcopt, rclass
version 16.0
  syntax , c(string asis)
  local 0 `c'
  syntax varlist(numeric) [, NOABSORB]
  local varlist : list uniq varlist
  return local varlist `varlist'
  return local mode `noabsorb'
end

* a file-naming option's content, <name>[, replace]: r(name) is the text before the first comma
* and r(rep) the text after it, each trimmed, with a pair of double quotes around the name taken
* off as Stata's string option takes them off the whole content. The name may not be empty and
* r(rep) may only be replace or empty. saveplots()'s stem must be a Stata name; Stata's own
* parser checks it, so the messages and return codes are the ones the name option type gives
cap prog drop wooldid_fnopt
prog def wooldid_fnopt, rclass
version 16.0
  syntax , opt(name) [c(string asis)]
  local k = strpos(`"`c'"', ",")
  if `k' == 0 local k = strlen(`"`c'"') + 1
  local nm = strtrim(substr(`"`c'"', 1, `k' - 1))
  local rep = strtrim(substr(`"`c'"', `k' + 1, .))
  if strlen(`"`nm'"') > 1 & substr(`"`nm'"', 1, 1) == `"""' & substr(`"`nm'"', -1, 1) == `"""' local nm = substr(`"`nm'"', 2, strlen(`"`nm'"') - 2)
  if `"`nm'"' == "" | !inlist(`"`rep'"', "", "replace") {
    dis as error "{p 0 4 2}Error: `opt'() should only contain `=cond("`opt'" == "saveplots", "a name", "a file name")' and, optionally, replace.{p_end}"
    exit 198
  }
  if "`opt'" == "saveplots" {
    local 0 , saveplots(`nm')
    syntax , [SAVEplots(name)]
    local nm `saveplots'
  }
  return local name `"`nm'"'
  return local rep `rep'
end

* the dose-variation estimability check. a treated cohort-
* period cell (_i, _t over targetflag rows, the factors that multiply c.contreat in the
* regression) whose dose takes one value has no identified dose slope: the slope column is
* collinear with the cell dummy and drops, and margins then averages a zero at the cell's full
* weight into the ame. every in-sample row carries a positive weight (the worker marks out
* w <= 0, which is also how a bootstrap count draw leaves an undrawn cluster), so one distinct
* value is the same as zero weighted within-cell variance. the cells are keyed on (_i, _t)
* alone: lattice pieces are not cells, and a piece without variation borrows another bin's
* slope rather than a zero (the observed run refuses that in wooldid_ccscreen). a cell after
* onset whose dose is zero throughout is dropped too: it has no slope either, and its rows
* would enter the ame at zero. a cell before onset whose dose is zero throughout is never
* dropped: the help tells users to write zeros where the dose is not naturally defined, which
* makes every pre-treatment cell of a treated unit such a cell, and its slope column is then a
* structural zero (the predicate the dose-slope screen in wooldid_ccscreen uses).
* under untreatedZero (cc) only the zero cells after onset are candidates; a constant nonzero
* cell there is left to wooldid_ccscreen. on the observed run they are refused unless
* safety(off); under safety(off) and in replications they are dropped as under the other
* types, since a draw can leave a cell with zero-dose rows only, and a replication must not
* stop a run the observed data allow.
* two guards. when no post-onset cell varies nothing at all is dropped, which keeps the
* all-dropped case's outcome: att reported, ame voided in wooldid_ccscreen.
* when no pre-onset cell varies the pre-onset cells are kept, since dropping all of them would
* leave the pretreatment margins subpop with no rows (r(461)). the drop stands under
* safety(off) and in replications; the caution is silenced there. gated on the user's own
* safety value, not the working one that contreatwithin rewrites to off, so a contreatwithin
* run still says that it dropped cells. `ifv' is the caller's tempvar, passed by name and
* changed in place. under untreatedZero the random state that breaks ties in a sort is put
* back when no such cell is found
cap prog drop wooldid_dosecells
prog def wooldid_dosecells
version 16.0
  syntax , ct(string) ui(string) ut(string) tf(string) tv(string) ttrev(string) ifv(string) [si(string) rm(string) cc(string)]
  local wdnz = ("`cc'" != "untreatedZero")
  if !`wdnz' local wdsrs = c(sortrngstate)
  tempvar dmin dmax
  qui gegen double `dmin' = min(`ct') if `ifv' == 1 & `tf' == 1, by(`ui' `ut')
  qui gegen double `dmax' = max(`ct') if `ifv' == 1 & `tf' == 1, by(`ui' `ut')
  * a cell after onset whose dose is zero throughout
  local wdz (`dmin' == 0 & `dmax' == 0 & `tv' >= `ttrev')
  if !`wdnz' {
    qui count if `wdz'
    if r(N) == 0 {
      set sortrngstate `wdsrs'
      exit
    }
    if "`rm'" == "" & "`si'" != "off" {
      dis as error "{p 0 4 2}Error: treated cohort-period cell contains all zero values for continuous treatment variable; specify safety(off) to ignore this.{p_end}"
      exit 322
    }
  }
  qui count if (`dmin' == `dmax' & `dmin' != 0 & `dmin' < . & `wdnz') | `wdz'
  if r(N) == 0 exit
  qui count if `dmax' > `dmin' & `dmax' < . & `tv' >= `ttrev'
  if r(N) == 0 exit
  qui count if `dmax' > `dmin' & `dmax' < . & `tv' < `ttrev'
  local wdctlpre = r(N) > 0
  tempvar cdrop ctag
  qui gen byte `cdrop' = (`dmin' == `dmax' & `dmin' != 0 & `dmin' < . & `wdnz' & (`tv' >= `ttrev' | `wdctlpre')) | `wdz'
  qui gegen byte `ctag' = tag(`ui' `ut') if `cdrop' == 1
  qui count if `ctag' == 1
  local wdctn = r(N)
  if `wdctn' == 0 exit
  qui replace `ifv' = 0 if `cdrop' == 1
  if "`rm'" == "" & "`si'" != "off" wooldid_lead dis as text "{p 0 4 2}Caution: estimability checks found `wdctn' treated cohort-period cell(s) with no within-cell variation in `ct', causing them to be dropped.{p_end}"
  c_local wdctndrop `wdctn'
end

* the lattice under contreatcontrols(untreatedZero). There the lattice enters only through the
* treated pieces, cell#level with a single # and no lattice main effect, so a row outside the
* treated cells (_i, _t and the target flag all 0) at a level other than the lowest carries a
* live column 0#0#0#level that margins never switches: its coefficient lands in the att and
* every event-study and plotted att, or, when all those rows share one level above the lowest,
* a treated piece dummy drops instead. The regression, the margins and the plots therefore run
* on a copy of the lattice in which every row outside the treated cells sits at the lowest
* in-sample level, the factor's base; treated rows keep their own levels. With no such row the
* copy is not made and nothing changes. `cp' is the caller's tempvar (one made here would die
* on return); the copy keeps the lattice's labels, its variable label being the lattice's name
* when it has none, so a dose plot's axis reads as before. The caller's lattice locals come
* back by c_local
cap prog drop wooldid_latuz
prog def wooldid_latuz
version 16.0
  syntax , lat(varname) cp(name) tf(varname) ifs(string asis)
  qui sum `lat' if `ifs', meanonly
  local lmin = r(min)
  qui count if `ifs' & `tf' == 0 & `lat' != `lmin'
  if r(N) == 0 exit
  qui gen double `cp' = cond(`ifs' & `tf' == 0, `lmin', `lat')
  local vl : value label `lat'
  if "`vl'" != "" label values `cp' `vl'
  local vl : variable label `lat'
  if `"`vl'"' == "" local vl `lat'
  label variable `cp' `"`vl'"'
  c_local latticevar `cp'
  c_local latticepart2hash ##i.`cp'
  c_local latticepart1hash #i.`cp'
end

* the lattice piece rules inside a replication (bootstrap, jackknife, randinf). The observed run
* refuses a treated cohort-period-by-lattice-bin piece that cannot fit its own dose function
* (wooldid_ccscreen): one dose value in a cell whose dose varies, a single nonzero value
* whatever the cell holds under untreatedZero, or 2 to p values under contreatpoly(p). A draw
* or a rerandomization forms its own pieces, and such a piece would take another bin's slope,
* so here its rows are dropped from the replication, as wooldid_dosecells drops whole cells;
* a plot cell left without rows then counts toward the "fewer than" caution. The rules are
* read on the rows estimation can use, all at once, before the drop. `ifv' is the caller's
* tempvar, changed in place; the tie-breaking random state is put back afterwards
cap prog drop wooldid_dosepieces
prog def wooldid_dosepieces
version 16.0
  syntax , lat(varname) ct(varname) ui(varname) ut(varname) tf(varname) ifv(varname) [cc(string) cp(integer 1)]
  local wdsrs = c(sortrngstate)
  tempvar plo phi clo chi fl
  qui gegen double `plo' = min(`ct') if `ifv' == 1 & `tf' == 1, by(`ui' `ut' `lat')
  qui gegen double `phi' = max(`ct') if `ifv' == 1 & `tf' == 1, by(`ui' `ut' `lat')
  qui gegen double `clo' = min(`ct') if `ifv' == 1 & `tf' == 1, by(`ui' `ut')
  qui gegen double `chi' = max(`ct') if `ifv' == 1 & `tf' == 1, by(`ui' `ut')
  qui gen byte `fl' = `plo' == `phi' & `plo' < . & (`clo' < `chi' | ("`cc'" == "untreatedZero" & `plo' != 0))
  if `cp' >= 2 {
    tempvar pv pn
    qui gegen byte `pv' = tag(`ui' `ut' `lat' `ct') if `ifv' == 1 & `tf' == 1
    qui gegen double `pn' = total(`pv') if `ifv' == 1 & `tf' == 1, by(`ui' `ut' `lat')
    qui replace `fl' = 1 if `pn' >= 2 & `pn' <= `cp'
  }
  qui replace `ifv' = 0 if `fl' == 1
  set sortrngstate `wdsrs'
end

* the integer gate and the i-positivity screen, called once by wooldid_worker right after the
* markout and skipped in replications. both read the rows estimation can use (`ifs' folds the
* markout). the gate refuses any non-integer value of i, t or ttre whatever safety() is set to;
* int() of a missing value is that missing value, so a missing onset (never treated) passes.
* under randinf() (ri) the gate also reads ttre on the randomization design rows, the if() rows
* with a cluster value, by the exact-one rule wooldid_rictl and wooldid_rirun use: the
* replications reassign onsets drawn from those rows, which can include rows the markout drops.
* the positivity screen refuses an i of zero or below unless safety(off). under ri with a
* screened contreat() dose (ct), it also takes wooldid_refatom's verdict on these rows, which are
* the rows a rerandomization can draw unless a design row has no i (the verdict is then 0). a
* subprogram because
* wooldid_worker sits at stata's per-program compiled-size ceiling
cap prog drop wooldid_intgate
prog def wooldid_intgate
version 16.0
  syntax , ivar(name) tvar(name) ttrevar(name) ifs(string asis) [si(string) ri clus(string) ifr(string asis) ct(string)]
  cap assert int(`ivar') == `ivar' & int(`tvar') == `tvar' & int(`ttrevar') == `ttrevar' if `ifs'
  if _rc == 0 & "`ri'" != "" {
    if `"`ifr'"' != "" cap assert int(`ttrevar') == `ttrevar' if ((`ifr') == 1) & !missing(`clus')
    else cap assert int(`ttrevar') == `ttrevar' if !missing(`clus')
  }
  if _rc != 0 {
    dis as error "{p 0 4 2}Error: one or more of your i, t and ttre variables take on non-integer values.{p_end}"
    exit 411
  }
  if "`si'" != "off" {
    cap assert `ivar' > 0 if `ifs'
    if _rc != 0 {
      dis as error  "{p 0 4 2}Error: `ivar' must consist of positive, non-zero integers, but does not.{p_end}"
      exit 411
    }
  }
  if "`ri'" != "" & "`ct'" != "" {
    * a design row with no i is out of `ifs' but back in every replication that rebuilds i from
    * the drawn onset (clusters inside cohorts), outside the rows the verdict reads, so it withholds
    * the leave
    if `"`ifr'"' != "" qui count if missing(`ivar') & !missing(`clus') & ((`ifr') == 1)
    else qui count if missing(`ivar') & !missing(`clus')
    if r(N) > 0 global WOOLDID_REFOKP 0
    else wooldid_refatom , ct(`ct') clus(`clus') ivar(`ivar') tvar(`tvar') ifs(`ifs') ri
  }
end

* whether a replication may skip the reference-pool screens (wooldid_amescreen modes bycoh and
* ccref): a sufficient condition, computed once per run, that no replication's reference pool can
* fail them. an atom is the rows sharing (cluster, i, t[, ttre]); t and the onset are constant in
* it, so it is all reference rows or none and lies in one pool under every contreatcontrols()
* type. a replication's pool is a union (on the re-id leg a multiset) of whole atoms, because
* every step between the resample and the screens removes atoms whole:
*   the markout and the nonmissing loop (row-level, but the same rows in every replication: they
*     read the data and the positivity of the weight only);
*   the replication weights (constant within a cluster: count, bayes, the jackknife's 0/1) and
*     the re-id leg's copies (whole clusters);
*   controlcheck2 in the worker's esf block and in wooldid_reltime (whole periods);
*   refperiodobserved and ttrefperiodobserved (esf) and nopre in wooldid_reltime (whole i);
*   the window rule ttre <= maxyearobserved + oostreatedcontrols (whole onsets);
*   wooldid_dosecells (whole treated cells, tf == 1 only, never a reference row);
*   randinf() (the onset is drawn per cluster, so the atom keeps one onset and one rebuilt i).
* a step added between the markout and the screens that removes part of a (cluster, i, t) cell
* voids this; the certification leg test_refpool.do pins designs (A, P, Z) whose replications
* the screens must still refuse. the bound: SS(pool) >= SS(any atom in it) >= SSmin, the pool's
* sd^2 >= SSmin/(Nmax - 1), and the anchor sd^2 <= R^2/2 (R the dose range on the universe), so
* no pool fails the 1e-5 sd ratio when SSmin > 1e-10*R^2*(Nmax - 1), every atom has two rows and
* R > 0 (a factor of 2 to spare). Nmax is the universe's row count, or with phys (the re-id
* leg) the cluster count times the largest cluster's row count. byCohort's other
* failure, a treated cohort with no reference row, cannot arise in a replication: every surviving
* i keeps its own first-period row as a reference row (wooldid_reltime), and esf drops every i
* without its reference-period row before the screen. the first-period row is a treated row only
* while the onset is constant within i, which the observed run's onset-constancy screen ensures
* unless safety(off); there the bootstrap caller passes onset, and an onset that varies within i
* withholds the leave (a rerandomization draws one onset per cluster, which i sits inside or is
* rebuilt from, so it needs no such check). `ifs' must be exactly the rows a replication can draw:
* wooldid_bootrun's smp, or under ri the observed run's markout sample (the replications keep
* rows the observed reltime dropped when the drawn onset allows them; wooldid_intgate withholds
* the leave when they can also take rows the markout dropped).
* the verdict comes back by c_local wdrefok, or under ri in the global WOOLDID_REFOKP for
* wooldid_rirun. unclustered, atoms are single rows and the verdict is 0
cap prog drop wooldid_refatom
prog def wooldid_refatom
version 16.0
  syntax , ct(varname) ivar(varname) tvar(varname) ifs(string asis) [clus(string) ttrevar(string) phys(integer 0) ri onset]
  local wdra_ok 0
  if "`clus'" != "" {
    local wdra_by `clus' `ivar' `tvar' `ttrevar'
    local wdra_by : list uniq wdra_by
    tempvar an asd ss nc ntg
    qui gegen double `an' = count(`ct') if `ifs', by(`wdra_by')
    qui count if `ifs' & `an' < 2
    if r(N) == 0 {
      qui gegen double `asd' = sd(`ct') if `ifs', by(`wdra_by')
      qui gen double `ss' = (`an' - 1)*`asd'^2 if `ifs'
      qui gstats sum `ss' if `ifs', meanonly
      tempname ssmin rng nmax
      scalar `ssmin' = r(min)
      qui gstats sum `ct' if `ifs', meanonly
      scalar `rng' = r(max) - r(min)
      scalar `nmax' = r(N)
      if `phys' {
        qui gegen double `nc' = count(`ct') if `ifs', by(`clus')
        qui gstats sum `nc' if `ifs', meanonly
        local wdra_nmx = r(max)
        qui gegen byte `ntg' = tag(`clus') if `ifs'
        qui count if `ntg' == 1
        scalar `nmax' = r(N) * `wdra_nmx'
      }
      if `ssmin' < . & `rng' > 0 & `ssmin' > 1e-10 * `rng'^2 * (`nmax' - 1) local wdra_ok 1
    }
  }
  if `wdra_ok' & "`onset'" != "" {
    tempvar omn omx
    qui gegen double `omn' = min(cond(`ttrevar' >= ., -8.9884656743115785e+307, `ttrevar')) if `ifs', by(`ivar')
    qui gegen double `omx' = max(cond(`ttrevar' >= ., -8.9884656743115785e+307, `ttrevar')) if `ifs', by(`ivar')
    qui count if `ifs' & `omn' != `omx'
    if r(N) > 0 local wdra_ok 0
  }
  if "`ri'" != "" global WOOLDID_REFOKP `wdra_ok'
  else c_local wdrefok `wdra_ok'
end

* wooldid keeps the rows where the if() expression equals exactly 1; stata's own
* if-qualifier keeps every nonzero value, missing included. the rule is deliberate - it is
* the reason a bare flag variable cannot drag its missing and out-of-range rows into the
* sample - and every forwarded copy of the expression uses it, so the estimation sample,
* the randomization design and the bootstrap frame agree. this names the rows the rule alone
* removes, with the count, and hands the count back so the dropped-observation total can
* include it. a subprogram because wooldid_worker sits at stata's per-program
* compiled-size ceiling. `ifv' is the caller's tempvar, passed by name (a tempvar made
* here would die on return); the count comes back by c_local into the caller's `wdvifexcl'
cap prog drop wooldid_ifrule
prog def wooldid_ifrule
version 16.0
  syntax , ifv(string)
  * missing is excluded from the count on purpose: excluding missing-valued rows is the
  * POINT of the rule, not an accident of it, and the help states it under Syntax
  qui count if `ifv' != 0 & `ifv' != 1 & `ifv' < .
  local wdvifn = r(N)
  if `wdvifn' > 0 wooldid_lead dis as text "{p 0 4 2}Caution: the if() expression is nonzero but not exactly 1 on `wdvifn' observation(s). wooldid keeps only the rows where it equals exactly 1.{p_end}"
  c_local wdvifexcl `wdvifn'
end

* ---------------------------------------------------------------------------
* F-collapse helper (on by default; nofastcollapse turns it off). Replaces the
* estimation sample with ONE row per (_i, _t, targetflag [, subgroup]) cell, carrying that
* cell's SUMMED weight and keeping the cell's FIRST row.
*
* WHY THE RETAINED ROW'S OTHER VALUES DO NOT MATTER. margins forms dydx(targetflag) as
* xb(tf=1) - xb(tf=0). Every regressor that does not interact with targetflag contributes
* identically to both terms and cancels, so the derivative is the cell coefficient and is
* constant within the cell. That is exactly the condition wooldid_validate's F-collapse
* gate enforces; outside it (contreatpoly() above 1, or the dose inside controls() or fe())
* the derivative varies observation by observation and the retained row would BE the estimand
* rather than an irrelevant carrier - which is why those combinations skip the collapse,
* with e(wdid_fcskip) naming the option responsible, rather than collapsing and reporting the
* wrong number. poisson is not a skip: every read there is on the linear index.
* contreat() and woolcontrols() are inside the condition rather than outside it: the retained
* row carries the cell's weighted mean of the dose and of each de-meaned control x' (below),
* which reproduces every read that is linear in them.
*
* The cancellation is algebraic, not bitwise: (S+c1)-(S+c0) keeps a residue of order
* ULP(|xb|), where S is the retained row's shared partial sum. Results therefore agree
* with the uncollapsed path to machine precision but are not bit-identical - measured to
* move no more than permuting the input rows moves the uncollapsed path itself. The one
* looser case is margins' own: its finite-difference Jacobian carries a rounding residue
* that depends on the retained row's control values, so with sampling weights, controls()
* and an event-study window the two paths agree only to margins' accuracy (up to about 1e-6
* relative on standard errors) and neither is exact.
*
* preserve/restore are NOT here on purpose: preserve is scoped to the program that issues
* it, so a preserve here would unwind the instant this program returned and every margins
* call would silently run on full data. Both live inline in the worker body.
cap prog drop wooldid_fcol
prog def wooldid_fcol, rclass
  syntax varname(numeric) , KEY(varlist) [WVARS(string) CONTreat(varlist numeric)]
  * rows in memory become exactly the estimation sample, so the margins calls' noesample
  * is equivalent to their usual e(sample) restriction, and any user if() is already folded in
  qui keep if `varlist' == 1
  * only the weight variables for the requested estimands exist
  local wv
  foreach v of local wvars {
    cap confirm variable `v'
    if _rc == 0 local wv `wv' `v'
  }
  tempvar ord pick
  qui gen long `ord' = _n
  * with contreat(), the surviving row carries the cell's estimand-weighted mean of the
  * continuous treatment, and likewise of each woolcontrols() x' (passed in the same list).
  * every estimand weight is w divided by a quantity that is constant inside an (i,t) cell
  * (w_per_it, w_per_i, t_per_i - see the weight construction), and `i' is in the key here
  * (on a treated row `_i' is `i'; x' is 0 on every other row), so the first weight variable
  * that exists serves as the analytic weight and the four estimands give the same mean.
  * the variable is recast to double first: a float store of the mean injects ~2.4e-8.
  * the mean is formed as sum(w*x)/sum(w) and written onto EVERY row of the cell, not by
  * gcollapse (mean) [aw=w] merge: that form writes MISSING onto zero-weight rows, and the
  * surviving row is the cell's first IN-SAMPLE row whether or not its weight is zero. a
  * cell whose weight total is zero or missing is declined by the guard below and keeps its
  * raw values.
  local cmv
  if "`contreat'" != "" {
    local wsrc
    if "`wv'" != "" local wsrc `: word 1 of `wv''
    * the per-variable temporaries are indexed by POSITION, not by the variable's name:
    * a name-built macro (cm_<varname>) would exceed Stata's 31-character local-name limit
    * for a contreat variable of 29 characters or more.
    * each variable carries its OWN weight sum, restricted to the rows where that variable
    * is non-missing. with a non-missing dose - which the caller guarantees, by zeroing the
    * if-marker on any row with a missing contreat value - this is the same denominator for
    * every variable and the same number as a single shared sum, bit for bit. it matters
    * only if a missing value ever reaches here: a shared denominator would divide a
    * numerator taken over the non-missing rows by a weight total taken over all of them,
    * and a cell whose values were ALL missing would sum to 0 over a positive weight total
    * and have its missing dose silently rewritten to 0. with the per-variable form the
    * partial case gives the correct weighted mean over the rows that have a value, and the
    * all-missing case leaves the weight total at 0, which the guard below declines.
    * note the scope: this makes the MEAN missing-aware, not the worker. the cell's summed
    * estimand weight, built further down with the row pick, still totals every row that
    * survived the e(sample) keep, so a row with a missing dose would contribute weight
    * without contributing a dose. that pairing is unreachable for the same reason the rest
    * of this is defensive - such a row is not in e(sample) - and is left alone deliberately
    * so the weight arithmetic stays bit-identical to the binary case
    local ck 0
    foreach cv of local contreat {
      local ctype : type `cv'
      if "`ctype'" != "double" qui recast double `cv'
      local ++ck
      tempvar cm`ck' cw`ck'
      if "`wsrc'" != "" {
        qui gen double `cm`ck'' = `cv' * `wsrc' if !missing(`cv')
        qui gen double `cw`ck'' = `wsrc'        if !missing(`cv')
      }
      else {
        qui gen double `cm`ck'' = `cv' if !missing(`cv')
        qui gen double `cw`ck'' = 1    if !missing(`cv')
      }
      local cmv `cmv' `cm`ck'' `cw`ck''
    }
    qui gcollapse (sum) `cmv', by(`key') merge replace
    local ck 0
    foreach cv of local contreat {
      local ++ck
      qui replace `cv' = `cm`ck'' / `cw`ck'' if `cw`ck'' != 0 & `cw`ck'' < .
    }
    qui drop `cmv'
  }
  * `replace' is required because each weight target is also its own source (the cell
  * sum is written back over the row-level weight in place)
  if "`wv'" != "" qui gcollapse (sum) `wv' (min) `pick' = `ord', by(`key') merge replace
  else            qui gcollapse (min) `pick' = `ord', by(`key') merge
  qui keep if `ord' == `pick'
  qui drop `ord' `pick'
  * deterministic row order: a tag-and-keep build returns panel order where a full
  * collapse returns key order, and row order alone perturbs a near-zero coefficient by
  * more than the collapse does - so the order is pinned rather than left to chance
  qui sort `key'
  return scalar ncell = _N
end

* ============================================================================
* subprogram: build the "every subgroup margin is equal" constraint chain for
* -test- out of the coefficient names Stata itself posted in e(b) after
*   margins ..., over(<sg>) pwcompare(effects) <marginsdof> post
* The names are READ BACK (colnames/coleq), never constructed from subgroup
* values, so they are valid by construction whatever the level values, level
* labels or variable name length; omitted (o.) columns are skipped. -half-
* selects the binary layout, where the posted e(b) carries the base-outcome half
* followed by the 1.<targetflag> half and only the second half is wanted;
* without -half- (continuous treatment) every column is used.
* Returns: sgchain (the chain, empty if fewer than 2 usable columns)
*          sgchainn (number of usable columns; the caller must require > 1,
*          since a one-term chain would test that margin against 0 instead)
* A subprogram because wooldid_worker sits near Stata's per-program compiled-size
* ceiling and this is used at four call sites.
* ============================================================================
cap prog drop wooldid_sgchain
prog def wooldid_sgchain
version 16.0
  syntax [, HALF]
  tempname sgcb
  matrix `sgcb' = e(b)
  local sgck = colsof(`sgcb')
  local sgccn : colnames `sgcb'
  local sgcce : coleq `sgcb'
  local sgcj0 = 1
  if "`half'" == "half" local sgcj0 = floor(`sgck'/2) + 1
  local sgcchain
  local sgcn 0
  forval sgcj = `sgcj0'/`sgck' {
    local sgcnm : word `sgcj' of `sgccn'
    local sgceq : word `sgcj' of `sgcce'
    if strmatch("`sgcnm'","*o.*") continue
    local sgcn = `sgcn' + 1
    if `sgcn' == 1 local sgcchain [`sgceq']`sgcnm'
    else local sgcchain `sgcchain' = [`sgceq']`sgcnm'
  }
  if `sgcn' < 2 local sgcchain
  c_local sgchain `"`sgcchain'"'
  c_local sgchainn `sgcn'
end

* F-collapse degeneracy screen for the subgroup reads. The subgroup section is the one place
* wooldid branches on a margins result being exactly zero: the omission marker margins writes
* into a returned name when b and V are both zero, the rank -test- assigns the
* subgroup-equality chain, a missing pairwise se. In a numerically singular direction of the
* VCE that zero is rounding residue of order 1e-16, and the collapse - which changes the
* summation order - can land it on either side, changing which horizons and subgroup equality tests are
* reported. The screen exists to raise one caution about that: each subgroup margins call is
* screened on its own r() the moment it returns, and the first flag disarms the caller's
* screen, so no later call is screened; the worker prints the caution after the result
* tables. A flag does not change where anything is evaluated; the run stays on the collapsed
* rows. Reads r() only through Mata, which never disturbs it. c_locals: fcsg 0 and fcguard caution on a flag. Kept out of the worker for
* compiled-size headroom.
cap prog drop wooldid_fcdeg
prog def wooldid_fcdeg
version 16.0
  syntax , [LEVels]
  * the tolerance and the `levels' switch are both argued in wooldid_fcdegx's own Mata
  * header and only cited here. 1e-9: residue sits near 1e-16 and the smallest real subgroup
  * contrast seen is 3.5e-5, so there are about seven orders of headroom either side.
  * `levels' suppresses the adjacent-difference contrast test, because event-study levels are
  * contrasted by whatever consumes e(V_es_*), which makes its own rank decision (the
  * simultaneous band at 1e-12 of the largest eigenvalue, three orders tighter),
  * and a 1e-9 contrast test there fires on every healthy run whose cluster count is below its
  * horizon count. Anyone moving the number must move it knowing it is paired with that other
  * tolerance, not chosen alone
  mata: wooldid_fcdegx(1e-9, "`levels'" != "")
  if "`fcdeg'" != "1" exit
  * one flag per run: disarm the caller's screen, so no later call is screened. The caution is
  * printed by wooldid_worker after the result tables, and only when the subgroup withholding
  * caution has not printed
  c_local fcsg 0
  c_local fcguard caution
end



*** parse-time screens for randomization inference (cluster nesting
*** in treatment-onset levels; refuse impvalues/contreatwithin; reps
*** xor exact; strata subset checks). kept out of wooldid_validate for size headroom.
cap prog drop wooldid_rictl
prog def wooldid_rictl
version 16.0
  syntax , [randinf(string) reps(integer -1) RIEXact clus(varlist) ttrevar(varname) ristrata(varname numeric) riprobs(string asis) impv(string) cw(string) ts(string) fn(string) cc(string asis) ifr(string asis) ptp(string asis) sg(varname numeric) ivar(varname) tvar(varname) si(string) psave(string) level(real 0) absp(string) side(string) oostreatedcontrols(integer 0) lt(string) mcfx(string) cfxl(string) replace]

  local rimethod `randinf'
  if "`rimethod'" != "shuffle" & "`rimethod'" != "probabilities" {
    dis as error "{p 0 4 2}Error: randinf() must be randinf(shuffle) or randinf(probabilities). Strata and assignment probabilities have their own options: ristrata() and riprobs().{p_end}"
    exit 198
  }
  if "`impv'" != "" {
    dis as error "{p 0 4 2}Error: randinf() is not compatible with impvalues.{p_end}"
    exit 198
  }
  * the p-value conventions are mutually exclusive
  if "`side'" != "" & !inlist("`side'", "left", "right") {
    dis as error "{p 0 4 2}Error: riside() must be riside(left), the share of rerandomizations at or below the observed statistic, or riside(right), the share at or above it.{p_end}"
    exit 198
  }
  if "`side'" != "" & "`absp'" != "" {
    dis as error "{p 0 4 2}Error: riside() and riabs are alternative p-value conventions; specify at most one.{p_end}"
    exit 198
  }
  if "`cw'" != "" {
    dis as error "{p 0 4 2}Error: randinf() is not compatible with contreatwithin.{p_end}"
    exit 198
  }
  * untreatedZero's model formulation requires the dose to be zero outside treated cohort-
  * periods; replications reassign onset while the dose path stays frozen, so every rep would
  * violate that structural premise and silently contaminate the null distribution. plain
  * equality suffices: validate already forces untreatedZero to be the sole contreatcontrols
  * token. contreat in general stays allowed - the test is of the sharp null, valid when timing
  * is as-if random given dose
  if `"`cc'"' == "untreatedZero" {
    dis as error "{p 0 4 2}Error: randinf() is not compatible with contreatcontrols(untreatedZero).{p_end}"
    exit 198
  }
  * makecfxplots plots the dose effects over the lattice bins, and the lattice types that bin on
  * treated units' rows (baseTreated*, byTreated*, byTtre*) form different bins in every
  * replication, so their plot cells have no randomization distribution. When the clusters lie
  * inside cohorts each replication rebuilds i, so byCohort and byCohortByTime re-bin with the
  * assignment as well: they are refused with the same message in the cohort check below. A
  * cfxlattice() variable replaces the lattice as the plot bins and is data, so it cannot move,
  * except when it (or a lattice() variable) is i itself and i is rebuilt: the shell then hands
  * the replications the rebuilt i in its place, so those bins follow the assignment, and that
  * is not refused. all and byTime, and byCohort and byCohortByTime
  * otherwise, bin on what the replications leave fixed; a new lattice type that bins on the
  * treatment assignment must be added to this list
  if "`mcfx'" != "" & "`cfxl'" == "" & (inlist("`lt'", "baseTreated", "baseTreatedPost", "baseTreatedPre", "baseTreatedRef") | inlist("`lt'", "byTreated", "byTreatedByTime", "byTtre", "byTtreByTime")) {
    dis as error "{p 0 4 2}Error: randinf() and makecfxplots are not compatible with some of the lattice types (here, `lt') that involve specifying a number of bins for wooldid to form automatically. Either change the lattice type or drop makecfxplots.{p_end}"
    exit 198
  }
  * one more randinf() refusal. pretrendtest: the Roth diagnostics are computed on an
  * event-study covariance and randomization inference produces none, so randinf() refuses
  * rather than substituting a randomization-distribution covariance
  if `"`ptp'"' != "" {
    dis as error "{p 0 4 2}Error: randinf() is not compatible with pretrendtest().{p_end}"
    exit 198
  }
  if `level' != 0 & (`level' < 10 | `level' > 99.99) {
    dis as error "{p 0 4 2}Error: level() must be between 10 and 99.99.{p_end}"
    exit 198
  }
  * risave(): the name rules are bootsave()'s (plain file name, cwd, replace to
  * overwrite), checked here BEFORE the replication loop runs rather than after it
  if "`psave'" != "" {
    local wdpfn `psave'
    if lower(substr("`wdpfn'", -4, 4)) == ".dta" local wdpfn = substr("`wdpfn'", 1, strlen("`wdpfn'") - 4)
    if strpos("`wdpfn'", "/") | strpos("`wdpfn'", "\") | "`wdpfn'" == "" {
      dis as error "{p 0 4 2}Error: risave() takes a plain file name (no directory part); the file is written to the current working directory.{p_end}"
      exit 198
    }
    cap confirm file "`wdpfn'.dta"
    if _rc == 0 & "`replace'" == "" {
      dis as error "{p 0 4 2}Error: risave(`wdpfn') - `wdpfn'.dta already exists in the working directory; specify risave(`wdpfn', replace) to overwrite it.{p_end}"
      exit 602
    }
  }
  * ritstat needs the replications' standard errors, so under it a user-typed
  * fastnose is ignored, with a caution unless safety(off): wooldid_validate clears it after
  * this call, which is what makes it ignored (this is a validation program and posts no
  * c_local). Without it a typed fastnose is honoured and not mentioned: the observed run
  * computes no standard errors
  if "`ts'" != "" & "`fn'" != "" & "`si'" != "off" wooldid_lead dis as text "{p 0 4 2}Caution: fastnose ignored with randinf().{p_end}"
  * -1 is an omitted reps(); a typed count must be positive
  if `reps' < 1 & `reps' != -1 {
    dis as error "{p 0 4 2}Error: reps() must be a positive integer.{p_end}"
    exit 198
  }
  if "`rimethod'" == "probabilities" {
    cap confirm numeric variable `clus'
    if _rc != 0 {
      dis as error "{p 0 4 2}Error: randinf(probabilities) requires a numeric cluster variable.{p_end}"
      exit 198
    }
    if `"`riprobs'"' == "" {
      dis as error "{p 0 4 2}Error: randinf(probabilities) requires riprobs().{p_end}"
      exit 198
    }
    if "`riexact'" != "" {
      dis as error "{p 0 4 2}Error: randinf(probabilities) supports reps() only, not riexact.{p_end}"
      exit 198
    }
  }
  if "`rimethod'" == "shuffle" {
    if `"`riprobs'"' != "" {
      dis as error "{p 0 4 2}Error: riprobs() is only for randinf(probabilities).{p_end}"
      exit 198
    }
    if "`riexact'" != "" & `reps' > 0 {
      dis as error "{p 0 4 2}Error: specify reps() or riexact, not both.{p_end}"
      exit 198
    }
  }
  if wordcount("`clus'") == 0 {
    dis as error "{p 0 4 2}Error: randinf() requires cluster().{p_end}"
    exit 198
  }
  if wordcount("`clus'") > 1 {
    dis as error "{p 0 4 2}Error: randinf() does not support multi-way clustering.{p_end}"
    exit 198
  }

  * sample for the data checks: the user's if-restriction, rows with a cluster value
  tempvar insmp
  * exact-one rule ((exp)==1), matching estimation's if-semantics: native truthiness would
  * admit rows with if-values like 2 or missing into the randomization design that never
  * enter estimation, giving false r459 nesting errors on bare-flag ifs and drifting the
  * design population. byte-parallel with rirun's smp below
  if `"`ifr'"' != "" qui gen byte `insmp' = ((`ifr') == 1) & !missing(`clus')
  else qui gen byte `insmp' = !missing(`clus')
  qui replace `insmp' = 0 if `insmp' >= .

  * the level accounting treats all missing codes as the single never-treated group,
  * but enumeration/probability matching distinguishes extended missings; require the
  * plain-missing convention outright
  qui count if `insmp' & `ttrevar' > .
  if r(N) > 0 {
    dis as error "{p 0 4 2}Error: randinf() requires ttre missing values be coded as plain missing (.), but some observations have extended missing codes (e.g., .a, .b).{p_end}"
    exit 459
  }

  * the design onset. The worker makes an onset after the last period, plus
  * oostreatedcontrols(), never-treated for the estimation, and the design does the same:
  * every check below (the cohort check, which runs only when the clusters lie inside cohorts), the
  * ever-treated count, the freedom check and the riprobs() level set read `wdpons', and
  * wooldid_rirun builds its cluster map by the same rule. The last period is max(t) over the
  * design sample, which contains the estimation sample, so the design never recodes an onset
  * that the estimation keeps in the window. The extended-missing screen above reads the raw
  * variable because this rule would fold .a into . The storage type is the timing variable's
  * own, so every onset the rule keeps is the same value, and prints the same, as before
  tempvar wdpons
  qui gstats sum `tvar' if `insmp', meanonly
  local wdpmaxt = r(max)
  local wdptyp : type `ttrevar'
  qui gen `wdptyp' `wdpons' = `ttrevar' if `insmp' & `ttrevar' <= `wdpmaxt' + `oostreatedcontrols'

  * nesting: each cluster must sit inside exactly one treatment-onset
  * level of the design onset - onset constant within cluster, and treated/never-treated rows
  * never mixed
  tempvar tmin tmax ntr nnv
  qui gegen double `tmin' = min(`wdpons') if `insmp', by(`clus')
  qui gegen double `tmax' = max(`wdpons') if `insmp', by(`clus')
  qui gegen double `ntr' = total(!missing(`wdpons')) if `insmp', by(`clus')
  qui gegen double `nnv' = total(missing(`wdpons')) if `insmp', by(`clus')
  tempvar wdpmix
  qui gen byte `wdpmix' = `insmp' & ((`ntr' > 0 & `nnv' > 0) | (`ntr' > 0 & `tmin' != `tmax'))
  qui count if `wdpmix'
  if r(N) > 0 {
    * the refusal rests on the documented design: markout-dead rows are in the randomization
    * design sample, and every design cluster must be onset-homogeneous. The screen therefore
    * runs on the wider design sample, which is why a specification that runs without
    * randinf() can be refused the moment randinf() is added.
    dis as error "{p 0 4 2}Error: randinf() requires each cluster have at most one treatment onset time period.{p_end}"
    dis as error " "
    exit 459
  }
  qui drop `wdpmix'

  * ---- the cluster designs randomization inference accepts. Each replication draws one onset
  * per cluster for all of its rows, so (1) at cluster() = i nothing is checked here and nothing
  * is rebuilt. Under any other cluster variable, on the design sample:
  * (2) every level of i lies inside one cluster (the cluster variable nests i: clustering
  * coarser than i, or the same partition under another name). Every level of i then draws one
  * onset, and the replications run as at cluster() = i: the cohort check does not run and
  * nothing is rebuilt.
  * (3) otherwise, the cohort check: each replication rebuilds i
  * from the onsets it drew (wooldid_rirun), which is a well-defined map only when (a) every
  * cluster lies inside one level of i (i constant within the cluster), (b1) the onset is
  * constant within each level of i, with no level mixing treated and never-treated rows, and
  * (b2) there is exactly one level of i per treatment-onset level. The never-treated may form
  * several levels of i, untreated cohorts (which may stand for onsets after the end of the
  * sample); the replications then assign cohorts rather than onsets (wooldid_rirun). Without
  * (a) the rebuilt i would merge the cohorts a cluster straddles, even at the observed
  * assignment; without (b) two i codes sharing an onset have no unique image, and a rebuilt
  * cell would pool them. A design that meets neither (2) nor (3) is refused, a hard error at
  * the same tier as the onset-constant-within-cluster check above and not reachable with
  * safety(off). The onset checked is the
  * design onset, the one the replications draw and the rebuild keys on, so a unit first
  * treated after the last period counts as never treated. Every check judges
  * only the rows with a non-missing i, the only rows the observed run can estimate on: the
  * rows with a missing i would otherwise form one level of i of their own, spanning whatever
  * clusters and onsets they carry, and every replication drops them as the observed run does
  * (wooldid_riirb). wooldid_rirun's rebuild gate applies the test of (2) to the same rows
  local wdpnest 1
  if "`clus'" != "`ivar'" {
    * (2) the cluster variable nests i
    tempvar wdpcgr wdpcmn wdpcmx
    qui gegen double `wdpcgr' = group(`clus') if `insmp' & !missing(`ivar')
    qui gegen double `wdpcmn' = min(`wdpcgr') if `insmp' & !missing(`ivar'), by(`ivar')
    qui gegen double `wdpcmx' = max(`wdpcgr') if `insmp' & !missing(`ivar'), by(`ivar')
    qui count if `insmp' & !missing(`ivar') & `wdpcmn' != `wdpcmx'
    if r(N) > 0 local wdpnest 0
    qui drop `wdpcgr' `wdpcmn' `wdpcmx'
  }
  if !`wdpnest' {
    local wdpcerr 0
    tempvar wdpimn wdpimx wdpitr wdpinv
    * (a) i constant within each cluster
    qui gegen double `wdpimn' = min(`ivar') if `insmp' & !missing(`ivar'), by(`clus')
    qui gegen double `wdpimx' = max(`ivar') if `insmp' & !missing(`ivar'), by(`clus')
    qui count if `insmp' & !missing(`ivar') & `wdpimn' != `wdpimx'
    if r(N) > 0 local wdpcerr 1
    qui drop `wdpimn' `wdpimx'
    * (b1) onset constant within each level of i, treated and never-treated rows never mixed
    qui gegen double `wdpimn' = min(`wdpons') if `insmp' & !missing(`ivar'), by(`ivar')
    qui gegen double `wdpimx' = max(`wdpons') if `insmp' & !missing(`ivar'), by(`ivar')
    qui gegen double `wdpitr' = total(!missing(`wdpons')) if `insmp' & !missing(`ivar'), by(`ivar')
    qui gegen double `wdpinv' = total(missing(`wdpons')) if `insmp' & !missing(`ivar'), by(`ivar')
    qui count if `insmp' & !missing(`ivar') & ((`wdpitr' > 0 & `wdpinv' > 0) | (`wdpitr' > 0 & `wdpimn' != `wdpimx'))
    if r(N) > 0 local wdpcerr 1
    qui drop `wdpimn' `wdpimx' `wdpitr' `wdpinv'
    * (b2) i constant within each treatment-onset level; the never-treated rows may span
    * several levels of i
    qui gegen double `wdpimn' = min(`ivar') if `insmp' & !missing(`ivar') & !missing(`wdpons'), by(`wdpons')
    qui gegen double `wdpimx' = max(`ivar') if `insmp' & !missing(`ivar') & !missing(`wdpons'), by(`wdpons')
    qui count if `insmp' & !missing(`ivar') & !missing(`wdpons') & `wdpimn' != `wdpimx'
    if r(N) > 0 local wdpcerr 1
    qui drop `wdpimn' `wdpimx'
    if `wdpcerr' {
      dis as error "{p 0 4 2}Error: for randomization inference, one of the following must hold: (1) the cluster variable is the cohort variable i, (2) all cohorts i are contained within clusters, or (3) clusters are contained within cohorts i and cohorts represent treatment onset groupings.{p_end}"
      exit 459
    }
    * makecfxplots: the rebuilt i re-bins byCohort and byCohortByTime with the assignment (see
    * the lattice refusal above)
    if "`mcfx'" != "" & "`cfxl'" == "" & inlist("`lt'", "byCohort", "byCohortByTime") {
      dis as error "{p 0 4 2}Error: randinf() and makecfxplots are not compatible with some of the lattice types (here, `lt') that involve specifying a number of bins for wooldid to form automatically. Either change the lattice type or drop makecfxplots.{p_end}"
      exit 198
    }
    * every treatment-onset cohort of the design (a non-missing level of the design onset; the
    * never-treated are not a cohort) must hold at least one row with a non-missing i. The
    * rebuild's onset-to-i map (wooldid_rirun) reads each cohort's i code from such a row, so
    * a cohort with none has no code, and the clusters that draw its onset would be given the
    * never-treated code. The checks above judge only rows with an i and so cannot see such a
    * cohort. The smallest such onset is named, printed as the data holds it
    tempvar wdpinn
    qui gegen double `wdpinn' = total(!missing(`ivar')) if `insmp' & !missing(`wdpons'), by(`wdpons')
    qui count if `wdpinn' == 0
    if r(N) > 0 {
      qui su `wdpons' if `wdpinn' == 0, meanonly
      local v = strtrim(string(r(min), "%18.0g"))
      dis as error "{p 0 4 2}Error: randinf() requires at least one row with a non-missing i in every treatment-onset cohort (onset `v' has none).{p_end}"
      exit 459
    }
    qui drop `wdpinn'
    * subgroups(): mechanically incompatible, not a judgment about the specification. the
    * worker's cell-constancy screen requires the subgroup variable to be constant within the
    * (i, t) cell; a rebuilt cell pools the clusters that drew one cohort, and those clusters
    * come from different observed cohorts, so sg varies inside it unless sg is globally
    * constant - error 411 in every replication. refused here rather than discovered replication
    * by replication. the subgroups()-constant-within-i requirement is a real estimand
    * constraint, not an implementation limit
    if "`sg'" != "" {
      dis as error "{p 0 4 2}Error: randinf() with a cluster variable other than the cohort variable is not compatible with subgroups().{p_end}"
      exit 198
    }
  }

  * subgroups() under randinf(): every cluster can become treated in a replication, so the
  * worker's subgroup screens - which run on the observed treated units only - must hold on the
  * whole design population, or a replication fails by a rule that is correlated with the
  * assignment it drew, which silently biases the reference distribution. The five screens below
  * are the worker's (negative values, integer values, cell containment, unit splitting, partial
  * labelling) with their onset clauses dropped; the sample is the design sample (the user's if
  * and a nonmissing cluster value), slightly wider than the estimation sample
  if "`sg'" != "" {
    cap assert `sg' >= 0 | `sg' >= . if `insmp'
    if _rc != 0 {
      dis as error "{p 0 4 2}Error: randinf() with subgroups() requires the subgroup variable to be a non-negative integer (or missing) for all observations in the sample.{p_end}"
      exit 411
    }
    cap assert `sg' == int(`sg') if `insmp'
    if _rc != 0 {
      dis as error "{p 0 4 2}Error: randinf() with subgroups() requires the subgroup variable to be a non-negative integer (or missing) for all observations in the sample.{p_end}"
      exit 411
    }
    tempvar sgmin sgmax
    qui gegen double `sgmin' = min(cond(`sg' >= ., ., `sg')) if `insmp', by(`ivar' `tvar')
    qui gegen double `sgmax' = max(cond(`sg' >= ., ., `sg')) if `insmp', by(`ivar' `tvar')
    cap assert `sgmin' == `sgmax' if `insmp'
    * UNLIFTABLE by safety(off): a subgroup that varies within an i-t cell
    * always splits some unit of i across subgroup levels too, so a safety(off) escape here
    * would only reach the unliftable split-unit refusal below.
    if _rc != 0 {
      dis as error "{p 0 4 2}Error: the subgroup variable varies within i-t cells. This is not allowed with randinf().{p_end}"
      exit 459
    }
    qui drop `sgmin' `sgmax'
    qui gegen double `sgmin' = min(cond(`sg' >= ., ., `sg')) if `insmp', by(`ivar')
    qui gegen double `sgmax' = max(cond(`sg' >= ., ., `sg')) if `insmp', by(`ivar')
    cap assert `sgmin' == `sgmax' if `insmp'
    * UNLIFTABLE by safety(off).
    * Under randinf() this screen runs over ALL units, because any cluster can be assigned
    * treatment in a replication, and each replication assigns one onset per cluster. A unit
    * that belongs to two subgroups has no well-defined subgroup in a replication that treats
    * it, so the share-weighted fallback the observed run offers has no counterpart here.
    * The worker's split-unit screen opens its error with this sentence, over treated units only.
    * The worker's own split-unit and partial-labelling screens keep their safety(off) escape;
    * this one and the partial-labelling screen below are absolute.
    if _rc != 0 {
      dis as error "{p 0 4 2}Error: some cohorts of the i variable take on multiple subgroup variable levels.{p_end}"
      exit 459
    }
    * partial labelling, the worker's screen with no relative-period clause: any row can carry a
    * treatment dummy in some replication. `sgmin' (by i over the design sample) is missing
    * exactly when the unit has no labelled row, so a wholly unlabelled unit passes, and a
    * unit labelled on some rows and missing on others is refused. UNLIFTABLE by safety(off),
    * like the split-unit screen above: a replication that treats such a unit would enter it
    * into its subgroup by its labelled share of sample weight, with nothing printed
    cap assert `sg' < . if `insmp' & `sgmin' < .
    if _rc != 0 {
      dis as error "{p 0 4 2}Error: the subgroup variable `sg' is missing for some in-sample row(s) of units of `ivar' that carry a subgroup value on their other rows. This plausibly is an error, and is not compatible with non-att estimands.{p_end}"
      exit 459
    }
    qui drop `sgmin' `sgmax'
    if "`ristrata'" == "" & "`rimethod'" == "shuffle" wooldid_lead dis as text "{p 0 4 2}Caution: subgroups() with randinf(shuffle) and no ristrata(): the shuffle also moves treated clusters across subgroups.{p_end}"
  }

  * strata: clusters must be strict subsets of strata
  * ristrata() with clusters inside cohorts composes and is deliberately not refused. ristrata()
  * constrains the generator - which onsets (with several untreated cohorts, which cohort
  * codes) a cluster may draw - and the rebuild is downstream of it: whatever assignment comes
  * out, i is regrouped by the drawn onset or cohort code, ttre is single-valued within the
  * rebuilt i, and the estimator is well defined. two consequences worth stating rather than
  * hiding. (1) the shuffle is within-stratum, so the level set it moves is preserved in every
  * stratum and hence globally: the rebuilt i has the same number of levels as the observed i,
  * which is the property randinf(probabilities) does not have. (2) a rebuilt cohort can pool
  * clusters from different strata when an onset value (or cohort code) appears in more than one
  * stratum's pool. that is the cohort definition doing its job (a cohort is an onset, or with
  * several untreated cohorts a level of i, not a stratum), and it is the same pooling the
  * unstratified case performs; it is recorded
  * here because a reader checking the strata invariant will otherwise expect strata to survive
  * into i
  if "`ristrata'" != "" {
    if "`rimethod'" != "shuffle" {
      dis as error "{p 0 4 2}Error: ristrata() is only for randinf(shuffle).{p_end}"
      exit 198
    }
    tempvar smin smax
    qui gegen double `smin' = min(`ristrata') if `insmp', by(`clus')
    qui gegen double `smax' = max(`ristrata') if `insmp', by(`clus')
    qui count if `insmp' & (`smin' != `smax' | missing(`ristrata'))
    if r(N) > 0 {
      dis as error "{p 0 4 2}Error: ristrata() requires clusters be subsets of strata (with no missing stratum values).{p_end}"
      exit 459
    }
  }

  * enough freedom to randomize: at least 2 clusters and 2 distinct onset groups of the design
  * onset (`ntr' and `tmin' read it)
  tempvar ctag consv
  qui gegen byte `ctag' = tag(`clus') if `insmp'
  qui count if `ctag' == 1
  local rinclus = r(N)
  qui gen double `consv' = cond(`ntr' > 0, `tmin', .) if `ctag' == 1
  qui glevelsof `consv' if `ctag' == 1, missing local(rilvls)
  local rinlvl : word count `rilvls'
  if `rinclus' < 2 | `rinlvl' < 2 {
    dis as error "{p 0 4 2}Error: too few clusters and/or treatment onset groups for randinf().{p_end}"
    exit 459
  }

  * randinf(probabilities): validate the riprobs() grammar against the design onset's
  * levels and the cluster values (the same mata parser the engine uses, run in check-only
  * mode, so the two can never drift). The parser is still handed the timing variable's own
  * name, which the first group must name
  if "`rimethod'" == "probabilities" {
    qui glevelsof `wdpons' if `insmp', missing local(rionslvls)
    qui glevelsof `clus' if `insmp', local(riclusvals)
    local riperr
    mata: wooldid_rip(st_local("riprobs"), "`ttrevar'", "`rionslvls'", "`riclusvals'", "", "")
    if "`riperr'" != "" {
      dis as error "{p 0 4 2}`riperr'{p_end}"
      exit 198
    }
  }
end


cap prog drop wooldid_bootctl
prog def wooldid_bootctl
version 16.0
*** the bootstrap option SCREEN. It runs
*** no loop, calls no Mata and returns nothing - the engine is wooldid_bootrun and the
*** rewiring is wooldid_bootwire. The deep checks live here rather than in wooldid_validate
*** for compiled-size headroom. si() is read only by the ignored-fastnose caution.
  syntax , [bootstrap(string) reps(integer -1) level(real 0) rseed(string) sb(string) bootdf(string) bdisp(string) bsave(string) randinf(string) impv(string) fn(string) attit(string) atti(string) attitime(string) si(string) clus(varlist) ifr(string asis) replace]

  * rseed() is validated before the stray screen: it is shared with randinf() and with the
  * simulated analytic band of simultaneousbands, whose runs leave this program at the
  * screen's exit below. with none of the three given, an invalid value is therefore refused
  * here rather than by the stray screen, with the same r(198)
  if "`rseed'" != "" {
    cap confirm number `rseed'
    local badseed = _rc != 0
    if `badseed' == 0 {
      if mod(`rseed',1) != 0 | `rseed' < 0 | `rseed' > 2147483647 local badseed 1
    }
    if `badseed' {
      dis as error "{p 0 4 2}Error: rseed() must be an integer between 0 and 2,147,483,647.{p_end}"
      exit 198
    }
  }
  * stray-companion screen: every companion requires the master option; level(), reps() and
  * rseed() are shared with randinf(), and rseed() also seeds the analytic simultaneousbands
  if "`bootstrap'" == "" {
    local bootstray
    if `reps' != -1 & "`randinf'" == "" local bootstray reps()
    if "`rseed'" != "" & "`randinf'" == "" & "`sb'" == "" local bootstray `bootstray' rseed()
    if "`bootdf'" != "" local bootstray `bootstray' bootdf()
    if "`bdisp'" != "" local bootstray `bootstray' bootcitype()
    if "`bsave'" != "" local bootstray `bootstray' bootsave()
    if "`bootstray'" != "" {
      dis as error "{p 0 4 2}Error: bootstrap options were specified without bootstrap().{p_end}"
      exit 198
    }
    exit 0
  }

  * master-option token
  if !inlist("`bootstrap'", "standard", "bayes") {
    dis as error "{p 0 4 2}Error: bootstrap() must be either bootstrap(standard) or bootstrap(bayes).{p_end}"
    exit 198
  }

  * reps() has no floor - low-rep runs are legitimate; see the help file on how many
  * replications inference needs. Omitted, it arrives here as -1 and is 100 (set in
  * wooldid_validate); a typed count must be positive
  if `reps' < 1 & `reps' != -1 {
    dis as error "{p 0 4 2}Error: reps() must be a positive integer.{p_end}"
    exit 198
  }

  * companion-value validation
  if `level' != 0 & (`level' < 10 | `level' > 99.99) {
    dis as error "{p 0 4 2}Error: level() must be between 10 and 99.99.{p_end}"
    exit 198
  }
  * bootsave(): the name rules (plain file name, cwd, replace to overwrite) are checked here
  * before the replication loop runs, so a name clash costs nothing rather than the whole
  * run (risave() checks in rictl)
  if "`bsave'" != "" {
    local wdbfn `bsave'
    if lower(substr("`wdbfn'", -4, 4)) == ".dta" local wdbfn = substr("`wdbfn'", 1, strlen("`wdbfn'") - 4)
    if strpos("`wdbfn'", "/") | strpos("`wdbfn'", "\") | "`wdbfn'" == "" {
      dis as error "{p 0 4 2}Error: bootsave() takes a plain file name (no directory part); the file is written to the current working directory.{p_end}"
      exit 198
    }
    cap confirm file "`wdbfn'.dta"
    if _rc == 0 & "`replace'" == "" {
      dis as error "{p 0 4 2}Error: bootsave(`wdbfn') - `wdbfn'.dta already exists in the working directory; specify bootsave(`wdbfn', replace) to overwrite it.{p_end}"
      exit 602
    }
  }

  * the acceleration jackknife deletes one resampling unit per fit; without cluster() that
  * unit is the observation, so it would be N delete-one-observation fits rather than G.
  * refuse, as bootdf(clusters) does
  if "`bdisp'" == "bca" & "`clus'" == "" {
    dis as error "{p 0 4 2}Error: bootcitype(bca) requires cluster().{p_end}"
    exit 198
  }

  * bootdf(): the reference distribution for the reported statistics. normal (the
  * default without cluster()) matches Stata's own bootstrap prefix; clusters (the default
  * with cluster()) uses t with G-1 degrees of
  * freedom, G being the number of resampling units, which is the usual small-sample
  * correction when the number of clusters is modest; a positive integer sets the
  * degrees of freedom directly
  if "`bootdf'" != "" {
    * without cluster() the resampling unit is the observation, so bootdf(clusters) would resolve
    * silently to t(N-1); refuse rather than substitute
    if "`bootdf'" == "clusters" & "`clus'" == "" {
      dis as error "{p 0 4 2}Error: bootdf(clusters) requires cluster().{p_end}"
      exit 198
    }
    if !inlist("`bootdf'", "normal", "clusters") {
      cap confirm number `bootdf'
      local baddf = _rc != 0
      if `baddf' == 0 {
        if mod(`bootdf',1) != 0 | `bootdf' < 1 local baddf 1
      }
      if `baddf' {
        dis as error "{p 0 4 2}Error: bootdf() must be bootdf(normal), bootdf(clusters), or bootdf(x) where x is a positive integer.{p_end}"
        exit 198
      }
    }
  }

  * bootcitype(): which inference family the printed tables show. Every family is computed
  * and stored in e() on every bootstrap run regardless; this option chooses only what is
  * displayed. percentile (the default) shows the classic asymmetric percentile interval and
  * the percentile p dual to it beside the bootstrap standard deviation, so b +/- c*se does
  * not reproduce the interval, the interval being the primary object; bc and bca likewise.
  * wald shows the internally-consistent Wald package on the bootstrap standard deviation,
  * where se, statistic, p and interval do all reproduce one another
  if "`bdisp'" != "" {
    if !inlist("`bdisp'", "percentile", "bc", "bca", "wald") {
      dis as error "{p 0 4 2}Error: bootcitype() must be percentile, bc, bca, or wald.{p_end}"
      exit 198
    }
  }

  * interaction refusals
  if "`randinf'" != "" {
    dis as error "{p 0 4 2}Error: bootstrap() may not be combined with randinf().{p_end}"
    exit 198
  }
  if "`impv'" != "" {
    dis as error "{p 0 4 2}Error: bootstrap() may not be combined with impvalues.{p_end}"
    exit 198
  }
  * the replications already run under fastnose (see the wdb_ro build in
  * the shell), so a typed fastnose is ignored: wooldid_validate clears it after this call,
  * and the caution prints unless the user typed safety(off)
  if "`fn'" != "" {
    if "`si'" != "off" wooldid_lead dis as text "{p 0 4 2}Caution: fastnose ignored with bootstrap().{p_end}"
  }
  if wordcount("`clus'") > 1 {
    dis as error "{p 0 4 2}Error: bootstrap() does not support multi-way clustering.{p_end}"
    exit 198
  }

  * cell-weighted estimand gate. att_it/att_i/att_itime aggregate with equal weight per
  * treatment cell, so a within-cluster weight multiplier cancels out of them: reweighting-based
  * replications hold the cell set fixed and omit the cell-sampling variance component. The
  * refusal stands under every safety() setting
  local cellwtd `attit' `atti' `attitime'
  if "`bootstrap'" == "bayes" & "`cellwtd'" != "" {
    dis as error "{p 0 4 2}Error: bootstrap(bayes) is not compatible with non-att estimands; please use bootstrap(standard).{p_end}"
    exit 198
  }
  * no nesting screen here, deliberately. i is an estimand-definition choice - which cohorts the
  * effects average over - and cluster() is a claim about dependence and assignment, so a cluster
  * finer than or cross-cutting i is a legitimate pairing. The one real mechanical case, a unit
  * straddling two resampling clusters being duplicated as a whole unit, has a rule in
  * wooldid_bootrun instead: it keeps i whenever the cluster does not nest it and lets a
  * twice-drawn sub-unit cluster arrive as duplicate rows inside its unit's cell. That regime
  * is decided there, on the same sample the resample runs on, rather than computed here and
  * passed down, so the two can never disagree

  * cluster-count sanity (resampling/reweighting needs at least two resampling units)
  if "`clus'" != "" {
    tempvar smp2 cgrp
    if `"`ifr'"' != "" qui gen byte `smp2' = ((`ifr')==1) & !missing(`clus')
    else qui gen byte `smp2' = !missing(`clus')
    qui gegen double `cgrp' = group(`clus') if `smp2'
    qui gstats sum `cgrp' if `smp2', nod
    if r(max) < 2 {
      dis as error "{p 0 4 2}Error: bootstrap() requires at least 2 clusters.{p_end}"
      exit 459
    }
    * this program runs from wooldid_validate before the estimation, so e(sample) does not
    * exist yet and this count includes clusters contributing no rows to the estimation
    * sample. the two-cluster refusal stays here, because the help pins it to parse time; the
    * wdb_C < 2 check in wooldid_bootrun, on the estimation sample, is its live twin
  }

end

cap prog drop wooldid_isub
prog def wooldid_isub, rclass
version 16.0
*** substitute a variable name inside a covariate payload, on token boundaries only: i.unit,
*** unit#c.t, c.x#i.unit, i.unit##c.t and a bare unit all rewrite; unitx and myunit do not.
*** The shell uses it to hand the physical re-id leg (wooldid_bootrun) covariate payloads keyed
*** to the fresh unit code. ivar is the name to replace, new its replacement, payload the
*** option payload (factor-variable notation allowed; every payload it is handed is a varlist
*** Stata has already unabbreviated). Returns r(payload), the rewritten payload, and r(n),
*** the number of substitutions made
  syntax , ivar(name) new(name) [payload(string asis)]
  local pat "(^|[ .#(])`ivar'(?=$|[ #)])"
  local n 0
  local s `"`payload'"'
  while ustrregexm(`"`s'"', "`pat'") {
    local ++n
    local s = ustrregexrf(`"`s'"', "`pat'", "$1`new'")
  }
  return local payload `"`s'"'
  return scalar n = `n'
end

cap prog drop wooldid_bootsave
prog def wooldid_bootsave
version 16.0
  * bootsave(): write the replication accumulators to <file>.dta in the working directory.
  * Plain file name only (it is the user's stated design: the file lands in the cwd), an
  * existing file needs bootsave()'s replace, and the build runs in its own frame so
  * the user's data are untouched
  syntax , file(string) acc(string) obsb(string) [wmat(string) wobs(real 1) seed(string) rng(string) replace]
  local fn `file'
  if lower(substr("`fn'", -4, 4)) == ".dta" local fn = substr("`fn'", 1, strlen("`fn'") - 4)
  if strpos("`fn'", "/") | strpos("`fn'", "\") | "`fn'" == "" {
    dis as error "{p 0 4 2}Error: bootsave() takes a plain file name (no directory part); the file is written to the current working directory.{p_end}"
    exit 198
  }
  cap confirm file "`fn'.dta"
  if _rc == 0 & "`replace'" == "" {
    dis as error "{p 0 4 2}Error: bootsave(`fn') - `fn'.dta already exists in the working directory; specify bootsave(`fn', replace) to overwrite it.{p_end}"
    exit 602
  }
  tempname bsf
  cap frame drop `bsf'
  frame create `bsf'
  cap noi frame `bsf' {
    mata: wooldid_bootsavemk("`acc'", "`obsb'", "", "", "`wmat'", `wobs')
    * the reproducibility record travels with the file
    char _dta[wooldid_engine] "bootstrap"
    char _dta[wooldid_seed] "`seed'"
    char _dta[wooldid_rngstate] "`rng'"
    label var _rep "bootstrap replicate (0 = observed estimates)"
    * quietly: Stata's own "file ... saved" lines would land mid-output; a failed save
    * still prints its error message here, under the cap noi
    qui save "`fn'.dta", replace
  }
  * `_rc' must be captured on the line immediately after the cap block and the `cap frame
  * drop' must stay BELOW it: _rc is reset by the very next command, so swapping the two
  * turns a failed save into rc 0 - the error below is skipped and the program prints "the
  * replication draws were written to ..." for a file that was never created. wooldid_risave
  * has the identical shape and the same constraint
  local wdbsrc = _rc
  cap frame drop `bsf'
  * CAUTION, NOT FATAL. The caller runs this after the replication loop and before the
  * deferred display, inside the post-loop window: an error here would leave bare `wooldid'
  * refusing to replay a run whose inference in e() is complete. Falling through reaches the
  * caller's marker clear, so the run stays replayable - no marker change.
  *
  * Nothing is printed here. The line - the caution or the success line - is handed back in
  * wdb_save_l1 and the caller prints it below the result tables, so the file is written
  * before the plots while its line still prints with the end-of-run cautions.
  *
  * The success line MUST stay in the else arm: on the failure path it would announce a
  * file that does not exist.
  *
  * Residual cost, accepted rather than mitigated: with an unwritable target `save, replace'
  * leaves any PREVIOUS file of that name byte-intact, so a quiet script that reads `fn'.dta
  * afterwards gets stale draws rather than an error. The rc is therefore handed back to the
  * caller, which posts it as e(boot_save_rc) so a script can still detect the loss.
  if `wdbsrc' != 0 {
    c_local wdb_save_l1 "Caution: bootsave(`fn') could not produce the replicate dataset (rc=`wdbsrc')."
  }
  else c_local wdb_save_l1 "bootsave(): the replicate draws were written to `fn'.dta."
  c_local wdb_save_rc `wdbsrc'
end

cap prog drop wooldid_bootcellsx
prog def wooldid_bootcellsx, eclass
version 16.0
  * rewires e(iteffects) and every e(cfx*) matrix to bootstrap inference from the cell
  * accumulators filled in wooldid_bootrun. Same families and the same conventions as the
  * coefficient rows; se is the bootstrap SD. Twins are posted per family so every family is retrievable
  * done() is the completed replication count: cfx cells resting on fewer draws than that are
  * counted from the percentile family's rewiring (each cell once) and reported in one caution
  syntax , cell(string) [ncfx(integer 0) names(string) bdisp(string) level(real 0) bootdf(string) nclus(integer 0) done(integer 0)]
  local bdisp = cond("`bdisp'" == "", "percentile", "`bdisp'")
  * the cells have no jackknife (the acceleration would need a delete-one-cluster jackknife of
  * every cell), so under bootcitype(bca) they carry the bias-corrected family, said so by
  * e(boot_iteffects_family) and by one caution for each surface that is rewired below
  local wdbbca = ("`bdisp'" == "bca")
  if `wdbbca' local bdisp bc
  * the accumulator index k pairs with the k-th NAME wooldid_bootrun recorded; a count
  * mismatch would misalign the cell tables silently, so it is an error, not a fallback
  if `ncfx' > 0 & `: word count `names'' != `ncfx' {
    dis as error "{p 0 4 2}Error: something about your given data/specification has uncovered a novel wooldid bug; please report it with information about your situation and the following text: wooldid_bootcellsx received `ncfx' continuous-treatment cell accumulators but `: word count `names'' matrix names; the bootstrap cell rewiring cannot pair them.{p_end}"
    exit 498
  }
  * the shell's level() defaults to 0 (meaning c(level)); resolve it here exactly as the
  * coefficient-row rewiring does, else al = 0.5 collapses every interval onto the median
  if `level' == 0 local level = c(level)
  local wdbdf = .
  if "`bootdf'" != "" & "`bootdf'" != "normal" {
    if "`bootdf'" == "clusters" local wdbdf = `nclus' - 1
    else local wdbdf = `bootdf'
    if `wdbdf' < 1 local wdbdf = .
  }
  local zc = cond(`wdbdf' < ., invt(`wdbdf', 1 - (100 - `level')/200), invnormal(1 - (100 - `level')/200))
  local famlist percentile bc wald
  * ---- iteffects: cols estimate(5) se(6) p(7) lb(8) ub(9)
  cap confirm matrix e(iteffects)
  if _rc == 0 {
    cap confirm matrix `cell'_gt
    if _rc == 0 {
      if `wdbbca' wooldid_lead dis as text "{p 0 4 2}Caution: bootcitype(bca) not compatible with iteffects; iteffects results show bc intervals instead.{p_end}"
      tempname gtsel
      foreach fam of local famlist {
        local ftag = cond("`fam'" == "percentile", "pctl", "`fam'")
        tempname gt`fam'
        matrix `gt`fam'' = e(iteffects)
        mata: wooldid_bootcellwire("`gt`fam''", 1, "`cell'_gt", 5, 6, 7, 8, 9, "`fam'", `level', `zc', `wdbdf')
        matrix colnames `gt`fam'' = `: colnames e(iteffects)'
        if "`fam'" == "`bdisp'" matrix `gtsel' = `gt`fam''
        * `ereturn matrix name = mat' MOVES its source: `gt`fam'' does not exist after
        * this line. That is why the colnames and the selected-family copy above must run
        * first. The cfx loop below has the same ordering requirement with a nastier
        * failure mode - see the note at its own move
        ereturn hidden matrix boot_`ftag'_iteffects = `gt`fam''
      }
      * `gtsel' is set iff `bdisp' is a member of `famlist', an invariant that rests on the
      * empty->percentile default and the bca->bc remap above. the `cap
      * confirm' is a belt, NOT a fallback: if the invariant ever breaks - a new bootcitype()
      * token, a new famlist branch - e(iteffects) and the cfx
      * matrices keep their analytic se/p/ll/ul while the family label posted on the next line
      * announces a bootstrap family, i.e. analytic inference under a bootstrap header with no
      * message. the two lines are meant to stand or fall together
      cap confirm matrix `gtsel'
      if _rc == 0 ereturn matrix iteffects = `gtsel'
      ereturn local boot_iteffects_family `bdisp'
    }
  }
  * ---- cfx matrices: cols b(1) se(2) t(3) pvalue(4) ll(5) ul(6) when the full shape is present
  local wdbcfxn 0
  local wdbcsh 0
  local wdbcmn .
  forval c = 1/`ncfx' {
    local nm : word `c' of `names'
    cap confirm matrix e(`nm')
    if _rc != 0 continue
    cap confirm matrix `cell'_cfx`c'
    if _rc != 0 continue
    * a cfx matrix has exactly two legal shapes: 6 columns (rows 1..6 of r(table)
    * transposed) or 1 column (b alone), the latter only outside the two engines (the worker
    * keeps 6 missing-padded columns under cfxplotnose when bootstrap() or randinf() is
    * given), where there are no inference columns to fill - nothing in between is ever produced, which is what makes
    * the hard-coded 1, 2, 4, 5, 6 below safe. wooldid_bootrun still built an accumulator
    * for the skipped matrices (it counts every e(wdid_cfxmats) entry), so this leaves an
    * unused accumulator rather than a mismatch - which is why the ncfx/names pairing check
    * above is done on the full list and not on the surviving one
    if colsof(e(`nm')) < 6 continue
    local ++wdbcfxn
    tempname cfsel
    foreach fam of local famlist {
      local ftag = cond("`fam'" == "percentile", "pctl", "`fam'")
      tempname cf`fam'
      matrix `cf`fam'' = e(`nm')
      if "`fam'" == "percentile" & `done' > 0 {
        mata: wooldid_bootcellwire("`cf`fam''", 0, "`cell'_cfx`c'", 1, 2, 4, 5, 6, "`fam'", `level', `zc', `wdbdf', `done')
        local wdbcsh = `wdbcsh' + `wdbcshort'
        local wdbcmn = min(`wdbcmn', `wdbcfew')
      }
      else mata: wooldid_bootcellwire("`cf`fam''", 0, "`cell'_cfx`c'", 1, 2, 4, 5, 6, "`fam'", `level', `zc', `wdbdf')
      * the t column is b/se under the reported se, whichever family
      * the Mata temporary is namespaced: a bare `M =' at a `mata:' prompt creates a global Mata
      * object that outlives the statement - Mata has no statement-local scope here - and would
      * silently overwrite any Mata matrix the user holds under that name, once per family per cfx
      * matrix, with no error raised. the sibling one-liners in wooldid_riwire's iteffects
      * blanking and in wooldid_ricellsx follow the same convention
      mata: wooldid_Mtmp = st_matrix("`cf`fam''"); wooldid_Mtmp[., 3] = wooldid_Mtmp[., 1] :/ wooldid_Mtmp[., 2]; st_matrix("`cf`fam''", wooldid_Mtmp)
      matrix colnames `cf`fam'' = `: colnames e(`nm')'
      matrix rownames `cf`fam'' = `: rowfullnames e(`nm')'
      if "`fam'" == "`bdisp'" matrix `cfsel' = `cf`fam''
      * e() names are capped at 32 characters; a cfx matrix name too long for the twin
      * prefix keeps only its selected family in the live matrix
      * this move (`ereturn matrix' erases its source) is CONDITIONAL on the 32-character
      * e()-name cap, so an ordering mistake above - reading `cf`fam'' after this line -
      * would abort r(111) only when the cfx matrix name happens to be short, and pass when
      * it is long. That is a failure whose presence depends on the length of the user's
      * continuous-treatment variable name and which reads as a data-dependent bug
      if strlen("boot_`ftag'_`nm'") <= 32 ereturn hidden matrix boot_`ftag'_`nm' = `cf`fam''
    }
    cap confirm matrix `cfsel'
    if _rc == 0 ereturn matrix `nm' = `cfsel'
  }
  if `wdbbca' & `wdbcfxn' > 0 wooldid_lead dis as text "{p 0 4 2}Caution: bootcitype(bca) not compatible with makecfxplots; makecfxplots results show bc intervals instead.{p_end}"
  if `wdbcsh' > 0 wooldid_lead dis as text "{p 0 4 2}Caution: `wdbcsh' continuous-treatment plot cell(s) are based on fewer than the number of completed replicates (as few as `wdbcmn').{p_end}"
end

cap prog drop wooldid_bootjnt
prog def wooldid_bootjnt, eclass
version 16.0
*** bootstrapped subgroup equality tests, subgroup contrast inference and CI flavors, all from the
*** name-aligned replication matrix. Every inverted quadratic form uses a listwise
*** complete-case covariance with a PSD/inversion guard: a dropped constraint posts missing,
*** never a residual-rank p. Equality-test e() names mirror the analytic surface exactly, so
*** the display's equality-test lines need no bootstrap branch.
  syntax , [level(real 0) acc(string) obsb(string) bootdf(string) bdisp(string) nclus(integer 0) jkacc(string) zrows(string) zfam(string)]
  * zrows() and zfam(): the e(pwsgs) rows and the equality tests that involve a structural-zero
  * dose level or a withheld pre-treatment dose row (wooldid_sgzero, list): they get no bootstrap
  * inference, the contrast rows blank in every family and the tests left out, and nothing prints
  local bdisp = cond("`bdisp'" == "", "percentile", "`bdisp'")
  if `level' == 0 local level = c(level)
  * reference distribution (bootdf()): missing = normal/chi-squared, else t/F with
  * these denominator degrees of freedom
  local wdbdf = .
  if "`bootdf'" != "" & "`bootdf'" != "normal" {
    if "`bootdf'" == "clusters" local wdbdf = `nclus' - 1
    else local wdbdf = `bootdf'
    if `wdbdf' < 1 local wdbdf = .
  }
  tempname wm
  matrix `wm' = e(wdidmainresults)
  local nmain = rowsof(`wm')
  local sgl `e(wdid_sglist)'
  local wdbncaut 0

  * -------- per-column (eq, name, scope) metadata via the positional walk
  * ALIGNMENT CONTRACT: k is a COLUMN INDEX into `acc' and `obsb', not merely a counter.
  * `obsb' is e(b); `acc' is J(reps, colsof(obsb)) carrying obsb's colnames, and every
  * replication is grabbed BY NAME into those columns (wooldid_bootrun). So "row k of the
  * stacked results tables = column k of e(b)" is load-bearing, and it holds for exactly
  * one reason: e(b), e(wdidmainresults) and every e(wdidsgresults_*) are cut from the
  * single rownamespool the worker builds - main rows first, then each subgroup block in
  * e(wdid_sglist) order, which is the order walked here. The `continue' below (subgroup
  * table absent) would shift every later k while `acc', built from e(b), would not skip:
  * silently mispairing every subsequent estimand. It cannot fire today because every run
  * with subgroups() posts one table per realized subgroup. If they ever do diverge the fix
  * is a name check of
  * `: colfullnames `acc'' against the walked row names, not a re-derivation
  local kk 0
  local rnames : rowfullnames `wm'
  foreach rn of local rnames {
    local ++kk
    gettoken eqn nmn : rn, parse(":")
    local nmn = subinstr("`nmn'", ":", "", 1)
    local wdbeq`kk' `eqn'
    local wdbnm`kk' `nmn'
    local wdbsg`kk' .
  }
  foreach sg of local sgl {
    tempname wsg
    * confirm before reading: `cap matrix X = e(absent)' yields a fabricated 1x1
    * missing scalar rather than failing (the trap bootwire already guards)
    cap confirm matrix e(wdidsgresults_`sg')
    if _rc != 0 continue
    matrix `wsg' = e(wdidsgresults_`sg')
    local rnames : rowfullnames `wsg'
    foreach rn of local rnames {
      local ++kk
      gettoken eqn nmn : rn, parse(":")
      local nmn = subinstr("`nmn'", ":", "", 1)
      local wdbeq`kk' `eqn'
      local wdbnm`kk' `nmn'
      local wdbsg`kk' `sg'
    }
  }
  local K `kk'

  * -------- allsgssame equality chains (mirror the analytic surface: computed
  * whenever the analytic run posted the scalar, i.e. >1 realized sg; computed
  * directly, not blanked and then filled)
  if `: word count `sgl'' > 1 {
    * The item list MUST cover every name the worker can post, which is the att family
    * PLUS its contreat twin under `itemtext = subinstr("`item'","att","ame",.)' (worker
    * 4218-4219). That mapping turns att_i into ame_i and att_itime into ame_itime, and
    * an earlier six-name list here omitted exactly those two - so under
    * bootstrap(bayes) + contreat() + subgroups() their ANALYTIC equality p-values were
    * never blanked and printed while e(boot_sgjt_absent) said they were absent. Keep all
    * eight in step with the worker's posting sites
    foreach it in att att_it att_i att_itime ame ame_it ame_i ame_itime {
      foreach pre in "" "pre_" {
        local eqwant = cond("`pre'" == "", "main", "pretreatment")
        local cols
        local ok 1
        foreach sg of local sgl {
          local found
          forval k = 1/`K' {
            if "`wdbeq`k''" == "`eqwant'" & "`wdbnm`k''" == "`it'" & "`wdbsg`k''" == "`sg'" local found `k'
          }
          if "`found'" == "" local ok 0
          else local cols `cols' `found'
        }
        * the fixed-metric rank test on the chain contrast of the subgroup level columns (recentred
        * draws, bootstrap-covariance metric), the randomization-inference engine's construction. the worker's
        * analytic scalar is always overwritten or blanked first, so no analytic p can stand under a
        * bootstrap header (the blank is not gated on `ok', which reports whether every subgroup's
        * column could be mapped)
        if "`e(joint_`pre'`it'_allsgssame)'" != "" ereturn scalar joint_`pre'`it'_allsgssame = .
        * a test over a structural-zero level is left out (zfam(), wooldid_sgzero): missing when the
        * observed run posted it (just above), else absent, and recorded as withheld for the reason
        * structuralzero
        if strpos(" `zfam' ", " joint_`pre'`it'_allsgssame ") {
          local wdbsgjtblank 1
          local wdbsgwhy = trim("`wdbsgwhy' " + cond(strpos(" `wdbsgwhy' ", " structuralzero ") == 0, "structuralzero", ""))
          continue
        }
        local jp .
        if `ok' {
          local mm : word count `cols'
          tempname Cm Wr
          matrix `Cm' = J(`mm'-1, `mm', 0)
          forval j = 1/`=`mm'-1' {
            matrix `Cm'[`j', `j'] = 1
            matrix `Cm'[`j', `j'+1] = -1
          }
          local jn 0
          local jw .
          mata: wooldid_bootqf("`acc'", "`obsb'", "`cols'", "`Cm'", "jp", "jn", "jw", "`Wr'")
        }
        if `jp' < . {
          ereturn scalar joint_`pre'`it'_allsgssame = `jp'
          matrix colnames `Wr' = joint_`pre'`it'_allsgssame
          tempname Wo
          matrix `Wo' = J(1, 1, `jw')
          matrix colnames `Wo' = joint_`pre'`it'_allsgssame
          if "`wdbsw'" == "" {
            tempname swall swobs
            matrix `swall' = `Wr'
            matrix `swobs' = `Wo'
            local wdbsw 1
          }
          else {
            matrix `swall' = `swall', `Wr'
            matrix `swobs' = `swobs', `Wo'
          }
        }
        else if `ok' | "`e(joint_`pre'`it'_allsgssame)'" != "" {
          ereturn scalar joint_`pre'`it'_allsgssame = .
          local wdbsgjtblank 1
          * `wdbsgwhy' carries the reason into e(), so it survives a replay, which a bare absent
          * flag does not. Only an unmapped column, a program bug, also prints a caution
          if `ok' local wdbsgwhy = trim("`wdbsgwhy' " + cond(strpos(" `wdbsgwhy' ", " nostatistic ") == 0, "nostatistic", ""))
          else local wdbsgwhy = trim("`wdbsgwhy' " + cond(strpos(" `wdbsgwhy' ", " unmapped ") == 0, "unmapped", ""))
          if !`ok' {
            local ++wdbncaut
            local wdbc`wdbncaut' the `pre'`it' subgroup-equality test could not be reported due to an unexpected bug in wooldid, possibly related to the values used to identify subgroups
          }
        }
      }
    }
    if "`wdbsw'" != "" {
      ereturn matrix boot_sgW = `swall'
      ereturn matrix boot_sgWobs = `swobs'
    }
    if "`wdbsgjtblank'" != "" {
      ereturn local boot_sgjt_absent 1
      * the bare flag says only that an across-subgroup equality test was withheld, and no
      * caution says why, so the reason is posted too. One or more of: nostatistic (the test
      * was attempted on the fixed metric and no statistic survived - fewer than 2 complete
      * replications carry every subgroup level, or the bootstrap covariance of those levels is
      * rank-deficient); unmapped (the tested columns could
      * not be matched to replication columns); structuralzero (a tested level is a structural
      * zero, wooldid_sgzero). Absence of the flag means no test was withheld, not that none was
      * attempted; a test the observed run did not post and whose columns cannot be matched is
      * not formed, and is not counted as withheld.
      if "`wdbsgwhy'" != "" ereturn local boot_sgjt_reason `wdbsgwhy'
    }
  }

  * -------- pairwise subgroup contrasts: keep the analytic point differences,
  * rewire se/z/p/ci from the bootstrap covariance of the matching estimand columns
  cap confirm matrix e(pwsgs)
  if _rc == 0 {
    tempname pw pwsd pwpct pwbc pwbca
    matrix `pw' = e(pwsgs)
    * every family for the contrast rows, exactly as for the coefficient tables:
    * always computed, always stored, bootcitype() selects which one is displayed
    matrix `pwsd' = `pw'
    matrix `pwpct' = `pw'
    matrix `pwbc' = `pw'
    matrix `pwbca' = `pw'
    local prn : rowfullnames `pw'
    local rr 0
    local pwunmapped 0
    local wdbnop `e(wdid_sgnopre)'
    local wdbnopr `e(wdid_sgnoprerow)'
    foreach rn of local prn {
      local ++rr
      gettoken eqn nmn : rn, parse(":")
      local nmn = subinstr("`nmn'", ":", "", 1)
      * eq = item (att/att_it/.../ame; pre-rows carry a pre-marked eq), name = JvsK
      local ispre = strpos("`eqn'", "pre") > 0
      local item = subinstr("`eqn'", "pre", "", 1)
      local item = subinstr("`item'", "_", "", 1)
      if !`ispre' local item `eqn'
      local eqwant = cond(`ispre', "pretreatment", "main")
      * with three or more subgroups Stata marks the base level in the pairwise row
      * name (1vs0bn.sg, not 1vs0.sg), so the marker must be tolerated on BOTH sides
      if regexm("`nmn'", "^([0-9]+)(bn?)?vs([0-9]+)(bn?)?([.].*)?$") {
        local sga = regexs(1)
        local sgb = regexs(3)
        local ka
        local kb
        forval k = 1/`K' {
          if "`wdbeq`k''" == "`eqwant'" & "`wdbnm`k''" == "`item'" & "`wdbsg`k''" == "`sga'" local ka `k'
          if "`wdbeq`k''" == "`eqwant'" & "`wdbnm`k''" == "`item'" & "`wdbsg`k''" == "`sgb'" local kb `k'
        }
        if "`ka'" != "" & "`kb'" != "" {
          local zc = cond(`wdbdf' < ., invt(`wdbdf', 1 - (100 - `level')/200), invnormal(1 - (100 - `level')/200))
          * the sd family for this contrast (the historical behaviour)
          local wdbse .
          * the only Mata call here with no output-name argument: wooldid_bootpw writes
          * the caller's local `wdbse' through a name HARDCODED inside the Mata function
          * (st_local("wdbse", ...)), so the local's name is part of that contract.
          * Renaming it here - the ordinary, safe-looking refactor - lands the Mata write
          * in a local nobody reads: `wdbse' stays missing, every row fails the test
          * below, and columns 2-6 of all four contrast families are blanked with no error
          * and no caution (pwunmapped never increments)
          mata: wooldid_bootpw("`acc'", `ka', `kb')
          if `wdbse' < . & `wdbse' > 0 {
            matrix `pwsd'[`rr', 2] = `wdbse'
            matrix `pwsd'[`rr', 3] = `pwsd'[`rr', 1]/`wdbse'
            matrix `pwsd'[`rr', 4] = cond(`wdbdf' < ., 2*ttail(`wdbdf', abs(`pwsd'[`rr', 3])), 2*normal(-abs(`pwsd'[`rr', 3])))
            matrix `pwsd'[`rr', 5] = `pwsd'[`rr', 1] - `zc'*`wdbse'
            matrix `pwsd'[`rr', 6] = `pwsd'[`rr', 1] + `zc'*`wdbse'
          }
          else {
            forval cc = 2/6 {
              matrix `pwsd'[`rr', `cc'] = .
            }
          }
          * the percentile family for the same contrast: a 1-vs-1 contrast is
          * bootstrapped as a coefficient - the difference of the two subgroup coefficients - so it gets
          * exactly the package a coefficient row gets. Its standard error is the standard deviation of
          * the contrast draws (wooldid_bootpw, computed just above) under every
          * display, never the interval inverted
          mata: wooldid_bootpp("`acc'", `ka', `kb', `level', "`obsb'", "wdplb", "wdpub", "wdpp", "wdpn", "wdpblb", "wdpbub", "wdpbp", "wdpz0")
          if `wdbse' < . & `wdbse' > 0 & `wdplb' < . & `wdpub' < . {
            matrix `pwpct'[`rr', 2] = `wdbse'
            matrix `pwpct'[`rr', 3] = `pwpct'[`rr', 1]/`wdbse'
            matrix `pwpct'[`rr', 4] = `wdpp'
            matrix `pwpct'[`rr', 5] = `wdplb'
            matrix `pwpct'[`rr', 6] = `wdpub'
          }
          else {
            forval cc = 2/6 {
              matrix `pwpct'[`rr', `cc'] = .
            }
          }
          if `wdbse' < . & `wdbse' > 0 & `wdpblb' < . & `wdpbub' < . {
            matrix `pwbc'[`rr', 2] = `wdbse'
            matrix `pwbc'[`rr', 3] = `pwbc'[`rr', 1]/`wdbse'
            matrix `pwbc'[`rr', 4] = `wdpbp'
            matrix `pwbc'[`rr', 5] = `wdpblb'
            matrix `pwbc'[`rr', 6] = `wdpbub'
          }
          else {
            forval cc = 2/6 {
              matrix `pwbc'[`rr', `cc'] = .
            }
          }
          * the BCa twin for the contrast, acceleration from the jackknife contrasts
          local wdpalb .
          local wdpaub .
          local wdpap .
          if "`jkacc'" != "" mata: wooldid_bootppa("`acc'", `ka', `kb', `level', "`obsb'", "`jkacc'", "wdpalb", "wdpaub", "wdpap")
          if `wdbse' < . & `wdbse' > 0 {
            matrix `pwbca'[`rr', 2] = `wdbse'
            matrix `pwbca'[`rr', 3] = `pwbca'[`rr', 1]/`wdbse'
            * an unavailable BCa family (no acceleration, or an adjusted endpoint level
            * outside (0,1)) blanks the p-value and interval only; the bootstrap SD stands
            if `wdpalb' < . & `wdpaub' < . {
              matrix `pwbca'[`rr', 4] = `wdpap'
              matrix `pwbca'[`rr', 5] = `wdpalb'
              matrix `pwbca'[`rr', 6] = `wdpaub'
            }
            else {
              forval cc = 4/6 {
                matrix `pwbca'[`rr', `cc'] = .
              }
            }
          }
          else {
            forval cc = 2/6 {
              matrix `pwbca'[`rr', `cc'] = .
            }
          }
        }
        else {
          * unmapped: blank rather than leave the analytic se/t/p/CI in a table the
          * display attributes to the bootstrap covariance (the blanking invariant,
          * applied here to any unmapped label as well)
          forval cc = 2/6 {
            matrix `pwsd'[`rr', `cc'] = .
            matrix `pwpct'[`rr', `cc'] = .
            matrix `pwbc'[`rr', `cc'] = .
            matrix `pwbca'[`rr', `cc'] = .
          }
          * not counted when every missing level is a pre-treatment row its subgroup table
          * withheld (e(wdid_sgnopre)), the rule wooldid_rijnt applies
          local wdbnx = `ispre'
          foreach s in `=cond("`ka'" == "", "`sga'", "")' `=cond("`kb'" == "", "`sgb'", "")' {
            local wdbnp : list posof "`s'" in wdbnop
            local wdbnr
            if `wdbnp' > 0 local wdbnr : word `wdbnp' of `wdbnopr'
            if !("`wdbnr'" == "all" | ("`wdbnr'" == "ame" & strpos("`item'", "ame") == 1)) local wdbnx 0
          }
          if !`wdbnx' local ++pwunmapped
        }
      }
      else {
        forval cc = 2/6 {
          matrix `pwsd'[`rr', `cc'] = .
          matrix `pwpct'[`rr', `cc'] = .
          matrix `pwbc'[`rr', `cc'] = .
          matrix `pwbca'[`rr', `cc'] = .
        }
        local ++pwunmapped
      }
      * a contrast with a structural-zero level keeps its estimate only (zrows(), wooldid_sgzero).
      * It is blanked after the walk above has run on it, because the Mata kernels there sort the
      * draws, which advances Stata's sort random-number state (c(sortrngstate)): skipping them
      * would change how every later tied sort orders its rows, the saved plot data among them
      if strpos(" `zrows' ", " `rr' ") {
        forval cc = 2/6 {
          matrix `pwsd'[`rr', `cc'] = .
          matrix `pwpct'[`rr', `cc'] = .
          matrix `pwbc'[`rr', `cc'] = .
          matrix `pwbca'[`rr', `cc'] = .
        }
      }
    }
    local pwc : colnames `pw'
    local pwc : subinstr local pwc "t" "`=cond(`wdbdf' < ., "t", "z")'", word
    local pwc : subinstr local pwc "z" "`=cond(`wdbdf' < ., "t", "z")'", word
    * the interval columns already carry the level: the worker names them lb<level>/ub<level>
    * select the displayed family, then post it and the family twins. `ereturn matrix' MOVES its
    * source, so the selection has to happen first
    if "`bdisp'" == "percentile"  matrix `pw' = `pwpct'
    else if "`bdisp'" == "bc"           matrix `pw' = `pwbc'
    else if "`bdisp'" == "bca"          matrix `pw' = `pwbca'
    else                                matrix `pw' = `pwsd'
    * every family and twin carries the same column names
    matrix colnames `pw' = `pwc'
    matrix colnames `pwsd' = `pwc'
    matrix colnames `pwpct' = `pwc'
    matrix colnames `pwbc' = `pwc'
    matrix colnames `pwbca' = `pwc'
    ereturn matrix pwsgs = `pw'
    ereturn hidden matrix boot_wald_pwsgs = `pwsd'
    ereturn hidden matrix boot_pctl_pwsgs = `pwpct'
    ereturn hidden matrix boot_bc_pwsgs = `pwbc'
    if "`jkacc'" != "" ereturn hidden matrix boot_bca_pwsgs = `pwbca'
    if `pwunmapped' > 0 {
      local ++wdbncaut
      local wdbc`wdbncaut' `pwunmapped' pairwise subgroup contrast row(s) could not be reported due to an unexpected bug in wooldid, possibly related to the values used to identify subgroups
    }
  }

  * -------- the CI flavors, the percentile p and the BC z0 were computed and posted by
  * wooldid_bootwire, which runs before this program. They moved there because the
  * percentile package became a display default and the table rewiring needs the
  * percentile interval and its dual p in hand; see the comment at that call site

  forval cc = 1/`wdbncaut' {
    wooldid_lead dis as text "{p 0 4 2}Caution: `wdbc`cc''.{p_end}"
  }
end

*** the randomization-inference engine. builds the cluster->onset map, generates assignments
*** (mata: wooldid_rix), runs the rep loop as nested quiet wooldid calls on a
*** rerandomized onset column, and hands the summary statistics back to the shell via
*** c_local (the shell restores the observed results and posts them to e())
cap prog drop wooldid_rirun
prog def wooldid_rirun
version 16.0
  syntax , y(varname) i(varname) t(varname) ttrevar(varname) clus(varlist) randinf(string) estimands(string) distname(string) [reps(integer 0) RIEXact ristrata(varname numeric) riprobs(string asis) RITStat repopts(string asis) repopts2(string asis) wtype(string) wexp(string) ifr(string asis) compname(string) obsb(string) accname(string) seaccname(string) cmpbname(string) cmpsename(string) cellacc(string) cell0(string) asgname(string) cohname(string) rseed(string) oostreatedcontrols(integer 0) excl(string) aseobs(string) si(string)]
  * the observed run's verdict on skipping the reference-pool screens (wooldid_refatom)
  local wdp_refok "${WOOLDID_REFOKP}"
  global WOOLDID_REFOKP
  if "${WOOLDID_REFNOSKIP}" != "" local wdp_refok 0
  * rseed(): seeds the assignment draws (Mata's jumble/runiform share Stata's RNG
  * state), set before anything random runs
  if "`rseed'" != "" set seed `rseed'
  * the RNG state before the first draw (e(ri_rngstate); risave())
  local wdp_rng0 = c(rngstate)

  * comparison-statistic scalars, read from the observed run's e() below
  tempname wdpo1 wdpo2 wdpo3 wdpo4

  * one row per cluster: its onset level and (optional) stratum
  tempvar smp
  if `"`ifr'"' != "" {
    * exact-one rule, byte-parallel with rictl's insmp
    qui gen byte `smp' = ((`ifr') == 1)
    qui replace `smp' = 0 if `smp' >= .
  }
  else qui gen byte `smp' = 1
  qui replace `smp' = 0 if missing(`clus')
  * the design onset, by wooldid_rictl's rule: an onset after the last period of the design
  * sample, plus oostreatedcontrols(), is never-treated, as the worker makes it for the
  * estimation. The cluster map below carries it in place of the onset as given, so the
  * assignment count and draws, the riprobs() levels, risave()'s onset columns and the
  * rebuild of i all read it
  tempvar wdpons
  qui gstats sum `t' if `smp', meanonly
  local wdpmaxt = r(max)
  local wdptyp : type `ttrevar'
  qui gen `wdptyp' `wdpons' = `ttrevar' if `smp' & `ttrevar' <= `wdpmaxt' + `oostreatedcontrols'
  * ---- whether i is rebuilt inside each replication from the drawn assignment.
  * When it runs. Only when the clusters lie inside cohorts: under a cluster() other than i,
  * some level of i spans several clusters, and wooldid_rictl has then verified that i is the
  * treatment-onset grouping and that every cluster lies inside one level of i. Otherwise every
  * level of i lies inside one cluster (cluster() is i or nests it), no level of i can draw
  * two onsets, and nothing is rebuilt. Judged, as in wooldid_rictl, on the rows with a
  * non-missing i
  local wdp_rebuild 0
  if "`clus'" != "`i'" {
    tempvar wdpcg wdpcmn wdpcmx
    qui gegen double `wdpcg' = group(`clus') if `smp' & !missing(`i')
    qui gegen double `wdpcmn' = min(`wdpcg') if `smp' & !missing(`i'), by(`i')
    qui gegen double `wdpcmx' = max(`wdpcg') if `smp' & !missing(`i'), by(`i')
    qui count if `smp' & !missing(`i') & `wdpcmn' != `wdpcmx'
    if r(N) > 0 local wdp_rebuild 1
    qui drop `wdpcg' `wdpcmn' `wdpcmx'
  }
  * ---- several untreated cohorts: when i is rebuilt and the never-treated rows of the design
  * span more than one level of i, the unit of assignment is the cohort. Each cluster carries
  * its cohort's code `wdpccd', and the code, not the onset, is what the shuffle moves and
  * riexact enumerates, so every cohort, each untreated cohort included, keeps its number of
  * clusters in every replication; a cluster's onset is the design onset of the cohort it
  * received (missing for an untreated cohort). Under randinf(probabilities) the onsets are
  * drawn from riprobs() as in every other design, and a cluster that draws none is then
  * placed in an untreated cohort (wooldid_rixc). A cluster's code is the i of its rows (one
  * value, by wooldid_rictl's check (a)); a cluster none of whose rows has an i takes the code
  * of its design onset's cohort, or when never treated the smallest untreated cohort's code.
  * Every other design draws onsets as below and leaves `wdpccd' empty
  local wdp_coh 0
  local wdpccd
  if `wdp_rebuild' {
    tempvar wdpcof
    qui gegen byte `wdpcof' = tag(`i') if `smp' & !missing(`i') & missing(`wdpons')
    qui count if `wdpcof' == 1
    if r(N) > 1 local wdp_coh 1
    qui drop `wdpcof'
  }
  if `wdp_coh' {
    tempvar wdpccd wdpcof
    qui gegen double `wdpccd' = max(`i') if `smp', by(`clus')
    qui gegen double `wdpcof' = max(`i') if `smp' & !missing(`wdpons'), by(`wdpons')
    qui replace `wdpccd' = `wdpcof' if `smp' & missing(`wdpccd') & !missing(`wdpons')
    qui gstats sum `i' if `smp' & missing(`wdpons'), meanonly
    qui replace `wdpccd' = r(min) if `smp' & missing(`wdpccd')
    qui drop `wdpcof'
  }
  tempname mpfr
  frame put `clus' `ttrevar' `ristrata' `wdpons' `wdpccd' if `smp', into(`mpfr')
  frame `mpfr' {
    * the map keeps the timing variable's own name, which the riprobs() parser checks against
    * the name the user wrote
    qui replace `ttrevar' = `wdpons'
    qui drop `wdpons'
    qui bysort `clus': keep if _n == 1
    if "`ristrata'" == "" {
      tempvar onestr
      qui gen byte `onestr' = 1
      local ristrata `onestr'
    }
    qui sort `ristrata' `clus'
    qui gen double __wdpassign = .
    * freeze the generation-time row identity. the assignment matrix is generated in the
    * (strata, cluster) sort order above, but frlink below re-sorts this frame by the cluster key
    * (frlink is sortpreserve for the master frame only), so a positional _n read at application
    * time attaches assignments to the wrong clusters whenever ascending cluster order crosses
    * stratum order - silently wrong stratified inference. __wdprow keys each row to its
    * generation-time matrix row, making any later reorder harmless
    qui gen long __wdprow = _n
    if `wdp_coh' qui gen double __wdpcoh = .
    * risave(): the cluster values and observed onsets (and with several untreated cohorts the
    * observed cohort codes) in generation-row order, so the assignment block of the saved file
    * can be labelled by cluster
    if "`asgname'" != "" {
      mata: st_local("wdp_clusvals", invtokens(strofreal(st_data(., "`clus'")', "%20.0g")))
      mata: st_local("wdp_obsons", invtokens(strofreal(st_data(., "`ttrevar'")', "%20.0g")))
      if `wdp_coh' mata: st_local("wdp_obscoh", invtokens(strofreal(st_data(., "`wdpccd'")', "%20.0g")))
    }
  }

  * assignments + counts (mata): fills the C x R matrix, sets wdp_R, the possible-
  * assignment count (double + string), and caution flags
  tempname wdpassign wdpP wdpL wdpcasg
  if "`asgname'" != "" local wdpassign `asgname'
  if "`cohname'" != "" local wdpcasg `cohname'
  if "`randinf'" == "probabilities" {
    * re-run the shared parser in engine mode: fills the probability matrix (rows in
    * ascending cluster order = the map frame's order) and the level vector
    frame `mpfr' {
      qui glevelsof `ttrevar', missing local(rionslvls)
      qui glevelsof `clus', local(riclusvals)
    }
    local riperr
    mata: wooldid_rip(st_local("riprobs"), "`ttrevar'", "`rionslvls'", "`riclusvals'", "`wdpP'", "`wdpL'")
    if "`riperr'" != "" {
      dis as error "{p 0 4 2}`riperr'{p_end}"
      exit 198
    }
  }
  if `wdp_coh' & "`randinf'" == "shuffle" {
    * several untreated cohorts: the cohort codes are shuffled (or enumerated) in place of the
    * onsets, so the count, the cautions, the enumeration ceiling and the observed assignment's
    * column are those of the codes; each cluster's onset is then read off the cohort it drew
    mata: wooldid_rix("`mpfr'", "`wdpccd'", "`ristrata'", `reps', ("`riexact'" != ""), "`wdpcasg'", "`wdpP'", "`wdpL'")
    if "`wdp_err'" == "" mata: wooldid_rixc("`mpfr'", "`wdpccd'", "`ttrevar'", "`wdpassign'", "`wdpcasg'", 0)
  }
  else {
    mata: wooldid_rix("`mpfr'", "`ttrevar'", "`ristrata'", `reps', ("`riexact'" != ""), "`wdpassign'", "`wdpP'", "`wdpL'")
    * several untreated cohorts under randinf(probabilities): every cluster that drew no onset
    * is placed in an untreated cohort, after all the onset draws
    if `wdp_coh' & "`wdp_err'" == "" mata: wooldid_rixc("`mpfr'", "`wdpccd'", "`ttrevar'", "`wdpassign'", "`wdpcasg'", 1)
  }
  if "`wdp_caut0'" != "" wooldid_lead dis as text "{p 0 4 2}Caution: `wdp_caut0'{p_end}"
  if "`wdp_err'" != "" {
    dis as error "{p 0 4 2}`wdp_err'{p_end}"
    exit 198
  }
  * conditionally degenerate designs (every stratum onset-homogeneous, or every riprobs()
  * row deterministic) pass the global freedom precheck but admit exactly one possible
  * assignment, so they would run to completion reporting a useless p (p=1, or p=1/(R+1) when
  * a deterministic table targets a non-observed assignment). both generators report the
  * support count in wdp_npd, and M==1 iff lnM==0 exactly (the per-stratum lnfactorial terms
  * cancel exactly; smallest nondegenerate M is 2), so the numeric compare cannot false-fire.
  * placed before the reps-vs-support cautions so a degenerate run is refused rather than
  * first advised to consider riexact
  if real("`wdp_npd'") == 1 {
    dis as error "{p 0 4 2}Error: the requested randomization design admits only one possible assignment.{p_end}"
    exit 459
  }
  if "`wdp_caut1'" != "" wooldid_lead dis as text "{p 0 4 2}Caution: `wdp_caut1'{p_end}"
  if "`wdp_caut2'" != "" wooldid_lead dis as text "{p 0 4 2}Caution: `wdp_caut2'{p_end}"

  * link the map into the data once; each rep refreshes the onset column from it
  tempvar lnk repons
  if `wdp_coh' tempvar repcoh
  qui frlink m:1 `clus', frame(`mpfr') generate(`lnk')
  local ndone 0
  local nfail 0
  tempname res
  matrix `res' = J(`wdp_R', `: word count `estimands'', .)
  local wtif
  if "`wtype'" != "" local wtif [`wtype'=`wexp']
  if `"`ifr'"' != "" local wtif `wtif' if (`ifr')
  local repcall `y' `i' `t'

  * ---- rebuild i inside each replication (`wdp_rebuild', set above).
  * What it builds. `repi' takes, for each row, the observed i code of the cohort whose
  * observed design onset equals the onset this replication drew for the row's cluster. Reusing
  * the observed codes rather than minting fresh ones is deliberate on three counts: at
  * the observed assignment the rebuilt i is the observed i exactly;
  * under randinf(shuffle) every onset value is drawn by some cluster, so the rebuilt i
  * carries exactly the observed level set; and any surface keyed on an i code means the
  * same thing in a replication as it does in the observed table.
  * Rows the cluster map does not reach (outside the design sample) take `wdp_ncode' - the
  * never-treated cohort's own code where the sample has never-treated units, and
  * otherwise a reserved code below every observed one. They are never-treated in every
  * replication (their `repons' is missing), so one code for all of them is the right
  * grouping. The estimation sample is a subset of the design sample - a row with no
  * cluster value is dropped by the clustered fit - so the sentinel never reaches an
  * estimated row, and the observed / replication asymmetry for such rows is unreachable
  * rather than merely unlikely. The else branch below (no never-treated rows in the design
  * sample, so the sentinel is one below the smallest observed code) is unreachable for a
  * second reason: a panel with no never-treated units is a design wooldid rejects outright
  * in its data setup, which runs before this loop. A row whose user i is missing takes a
  * missing rebuilt i (wooldid_riirb): the observed run drops it, and so does every
  * replication. With several untreated cohorts `repi' takes the cohort code the row's cluster
  * drew instead (the table then maps every code to itself), and `wdp_ncode' is the smallest
  * untreated cohort's code.
  tempvar repi
  if `wdp_rebuild' {
    * the onset -> i-code table, one row per distinct NON-MISSING level of the design onset
    * (the onset the replications draw); the bijection rictl verified on that onset makes
    * the i code on the tagged row the cohort's code. The tagged row must carry an i code: a
    * row whose i is missing would put a missing code in the table, and every cluster drawing
    * that onset would then lose its rows from the replication
    tempvar wdpotag
    tempname wdpomap
    if `wdp_coh' {
      * several untreated cohorts: the replications draw the cohort code itself, so the table
      * maps every cluster's code to itself
      qui gegen byte `wdpotag' = tag(`wdpccd') if `smp'
      mata: st_matrix("`wdpomap'", select(st_data(., "`wdpccd'"), st_data(., "`wdpotag'") :== 1) * (1, 1))
    }
    else {
      qui gegen byte `wdpotag' = tag(`wdpons') if `smp' & !missing(`wdpons') & !missing(`i')
      mata: st_matrix("`wdpomap'", select(st_data(., ("`wdpons'", "`i'")), st_data(., "`wdpotag'") :== 1))
    }
    qui drop `wdpotag'
    qui count if `smp' & missing(`wdpons')
    if r(N) > 0 {
      qui gstats sum `i' if `smp' & missing(`wdpons'), meanonly
      local wdp_ncode = r(min)
    }
    else {
      qui gstats sum `i' if `smp', meanonly
      local wdp_ncode = r(min) - 1
    }
    * the replications' i, created here so `repcall' can name it; each replication fills it
    * from its drawn assignment before its fit
    qui gen double `repi' = .
    local repcall `y' `repi' `t'
    * a covariate that names i follows the rebuilt i: the shell's second option
    * string carries the placeholder where the name stood, and the placeholder becomes the
    * rebuilt i's own name. Empty when no fe() or controls() term, lattice() or cfxlattice()
    * names i, and never read when nothing is rebuilt
    if `"`repopts2'"' != "" local repopts : subinstr local repopts2 "__wdprepi" "`repi'", all
  }
  * the comparator is the observed run itself: its estimates (and under ritstat its own
  * standard errors) are what every replication is ranked against, read here while the
  * observed e() is still live - the shell stored it before this call, nothing above replaces
  * it, and the first replication below is the first nested fit. The display shows the same
  * estimates. The statistics are held in tempname SCALARS: a local's decimal round-trip
  * re-parses one ulp off, which would break the exact test's observed-is-a-member property
  * (b >= local-copy-of-b evaluates false).
  * the comparison statistics must be valid: a missing one (e.g. a degenerate observed SE under
  * ritstat) would silently zero every tail count - exact p = 0 with no message. the shell
  * restores the observed estimation results bit-intact on these error paths. A statistic that
  * cannot be read at all is set to missing, so the one refusal below covers that case too
  local ec 0
  foreach ee in `estimands' {
    local ++ec
    if "`ritstat'" == "" cap scalar `wdpo`ec'' = _b[main_`ee']
    else cap scalar `wdpo`ec'' = _b[main_`ee']/_se[main_`ee']
    if _rc != 0 scalar `wdpo`ec'' = .
    if missing(`wdpo`ec'') {
      dis as error "{p 0 4 2}Error: statistic for `ee' is missing (unidentified observed estimate or standard error) in baseline specification.{p_end}"
      exit 459
    }
  }
  * export the comparison statistics actually used for the tail counts, guarded valid above;
  * the caller posts them as e(ri_comparator)
  if "`compname'" != "" {
    matrix `compname' = J(1, `: word count `estimands'', .)
    local ec 0
    foreach ee in `estimands' {
      local ++ec
      matrix `compname'[1, `ec'] = `wdpo`ec''
    }
    matrix colnames `compname' = `estimands'
  }
  * the full comparator vector (the observed e(b)) and, name-aligned to its column set, the
  * R x K accumulator every reported surface is built from. Under ritstat a parallel R x K of
  * replication standard errors (the rep's own e(V) diagonal) and the observed run's own
  * standard errors (its e(V) diagonal)
  local wdp_K 0
  if "`accname'" != "" {
    matrix `cmpbname' = `obsb'
    local wdpnames0 : colfullnames `obsb'
    local wdp_K = colsof(`obsb')
    matrix `accname' = J(`wdp_R', `wdp_K', .)
    matrix colnames `accname' = `wdpnames0'
    if "`seaccname'" != "" {
      matrix `seaccname' = J(`wdp_R', `wdp_K', .)
      matrix colnames `seaccname' = `wdpnames0'
      matrix `cmpsename' = J(1, `wdp_K', .)
      matrix colnames `cmpsename' = `wdpnames0'
      cap confirm matrix e(V)
      if _rc == 0 mata: wooldid_ricse("`cmpsename'", `wdp_K')
    }
  }
  * cell accumulators for the continuous-treatment (cfx) matrices, keyed by row name from
  * the observed run's matrices, plus a one-row comparator harvest of the observed cells
  * themselves
  local wdp_ncfx 0
  if "`cellacc'" != "" {
    foreach cm in `e(wdid_cfxmats)' {
      cap confirm matrix e(`cm')
      if _rc != 0 continue
      local ++wdp_ncfx
      mata: wooldid_bootcellkeys("e(`cm')", "`cellacc'_cfx`wdp_ncfx'", `wdp_R', 0)
      mata: wooldid_bootcellkeys("e(`cm')", "`cell0'_cfx`wdp_ncfx'", 1, 0)
      if "`seaccname'" != "" {
        mata: wooldid_bootcellkeys("e(`cm')", "`cellacc'_cfx`wdp_ncfx'se", `wdp_R', 0)
        mata: wooldid_bootcellkeys("e(`cm')", "`cell0'_cfx`wdp_ncfx'se", 1, 0)
      }
      local wdb_cfxname`wdp_ncfx' `cm'
    }
    if `wdp_ncfx' > 0 mata: wooldid_bootcells("`cell0'", 1, `wdp_ncfx', ("`seaccname'" != ""))
  }
  c_local wdp_ncfx `wdp_ncfx'
  forval kk = 1/`wdp_ncfx' {
    c_local wdb_cfxname`kk' `wdb_cfxname`kk''
  }
  * under an enumeration one column is the observed assignment itself (`wdp_obsrow', 0
  * otherwise). It is not fitted: its row of every accumulator is filled here from the
  * comparator, so the observed statistic is a member of its own reference set and is counted
  * once. Submatrix assignment keeps the accumulators' stripes
  if `wdp_obsrow' > 0 {
    local ec 0
    foreach ee in `estimands' {
      local ++ec
      matrix `res'[`wdp_obsrow', `ec'] = `wdpo`ec''
    }
    if "`accname'" != "" {
      matrix `accname'[`wdp_obsrow', 1] = `cmpbname'
      if "`seaccname'" != "" matrix `seaccname'[`wdp_obsrow', 1] = `cmpsename'
      forval c = 1/`wdp_ncfx' {
        matrix `cellacc'_cfx`c'[`wdp_obsrow', 1] = `cell0'_cfx`c'
        if "`seaccname'" != "" matrix `cellacc'_cfx`c'se[`wdp_obsrow', 1] = `cell0'_cfx`c'se
      }
    }
  }
  * the failure monitor: once failed replications reach 20% of the requested count the run
  * stops, unless the user's own safety() is off or fewer than 20% of the requested
  * replications remain to be run, in which case it cautions once and continues
  local wdp_mon 0
  local wdp_eol 0
  * the progress lines open with one blank line, below the command line or below the message
  * block, and the message block's lead blank line (wooldid_lead) is spent here
  global WOOLDID_LEAD
  dis as text " "
  dis as text "Rerandomizations (`wdp_R'): " _continue
  forval r = 1/`wdp_R' {
    * set when the monitor's caution has already printed this replication's x
    local wdp_xdone 0
    * time replications 1-5 and print a projection (Stata timer 100)
    if `r' == 1 & `wdp_R' > 5 {
      timer clear 100
      timer on 100
    }
    if `r' == 6 {
      timer off 100
      qui timer list 100
      local wdp_proj = r(t100)/5*`wdp_R'
      timer clear 100
      local wdp_ptxt = cond(`wdp_proj' < 90, strofreal(round(`wdp_proj')) + " s", strofreal(round(`wdp_proj'/60)) + " min")
      * the projection gets a line of its own, indented by two, and the marks resume below it
      dis as text _newline " " _continue
      dis as text " (~`wdp_ptxt' projected for `wdp_R' rerandomizations)" _continue
      dis as text _newline "  " _continue
    }
    * the observed assignment's column, filled before the loop
    if `r' == `wdp_obsrow' {
      local ++ndone
      dis as text "." _continue
      if mod(`r', 50) == 0 dis as text " " `r' _newline "  " _continue
      local wdp_eol = mod(`r', 50) == 0
      continue
    }
    frame `mpfr': qui replace __wdpassign = el("`wdpassign'", __wdprow, `r')
    cap drop `repons'
    qui frget `repons' = __wdpassign, from(`lnk')
    * with several untreated cohorts, the cohort code this replication drew, beside the onset
    if `wdp_coh' {
      frame `mpfr': qui replace __wdpcoh = el("`wdpcasg'", __wdprow, `r')
      cap drop `repcoh'
      qui frget `repcoh' = __wdpcoh, from(`lnk')
    }
    * regroup i by the onset this replication drew, or with several untreated cohorts by the
    * cohort code it drew (see the block above). `repi' is
    * overwritten in place rather than dropped and regenerated: `repcall' already names it
    if `wdp_rebuild' {
      if `wdp_coh' mata: wooldid_riirb("`repcoh'", "`repi'", "`wdpomap'", `wdp_ncode', "`i'")
      else mata: wooldid_riirb("`repons'", "`repi'", "`wdpomap'", `wdp_ncode', "`i'")
    }
    * ---- the nested-replication idiom (this shape recurs at three sites in wooldid_bootrun:
    * re-id, count and jackknife; it is explained once, here). three parts, each
    * load-bearing:
    *  (1) `nobreak' is what makes WOOLDID_REPMODE un-leakable. it is a global, and an
    *      interrupt landing between the set and the clear would carry it into the user's
    *      session, where wooldid_worker would read it and silently skip the
    *      diagnostic e() returns of the user's next run.
    *  (2) `_rc' is stashed into a local on the very next line because any program called in
    *      between resets it: with `prog def pp' whose body is `cap error 0', `cap error 459'
    *      followed by `pp' leaves the caller at _rc == 0. (clearing a global does not reset
    *      it, so the stash is merely defensive here, and genuinely load-bearing in
    *      wooldid_bootrun, where a `dis' and a frame block sit between the capture and the
    *      read.) `cap error `wdrepdone'' re-raises it so `if _rc == 1' can pass a user break
    *      through while other failures become `badrep'.
    *  (3) what a missed rc costs: nothing in wooldid clears e() on failure, so a failed
    *      replication leaves the PREVIOUS fit's e(b) in place (the observed run's, before the
    *      first replication). without `badrep' the grab would succeed and write that draw into
    *      row r a second time - a duplicated point in the reference distribution, with no
    *      error and no `x' printed
    nobreak {
      global WOOLDID_REPMODE 1
      if "`wdp_refok'" == "1" global WOOLDID_REFSKIP 1
    cap qui wooldid `repcall' `repons' `wtif' , `repopts'
      local wdrepdone = _rc
      global WOOLDID_REPMODE
      global WOOLDID_REFSKIP
    }
    cap error `wdrepdone'
    if _rc == 1 {
      dis as result " "
      error 1
    }
    local badrep 0
    if _rc != 0 local badrep 1
    if `badrep' == 0 {
      local ec 0
      foreach ee in `estimands' {
        local ++ec
        if "`ritstat'" == "" {
          cap matrix `res'[`r', `ec'] = _b[main_`ee']
          * mirror the t-branch missing check so whole-row blanking keeps a single
          * completed-row set (nuse == ndone for every column)
          if _rc == 0 {
            if missing(`res'[`r', `ec']) local badrep 1
          }
        }
        else {
          cap matrix `res'[`r', `ec'] = _b[main_`ee']/_se[main_`ee']
          if _rc == 0 {
            if missing(`res'[`r', `ec']) local badrep 1
          }
        }
        if _rc != 0 local badrep 1
      }
    }
    * all or nothing: the replication's e(b) is grabbed into row r by name (ame-family
    * structural zeros blanked: a voided ame replication is |0| < |obs| and would otherwise count
    * as a non-exceedance; under ritstat also this replication's own standard errors), and the
    * replication completes only if that row carries every element the observed run estimated
    * (and, under ritstat, a usable standard error for every element the observed run
    * studentizes). Otherwise wooldid_rirowq blanks the whole row and the replication is a
    * failure, so every accumulator rests on the same completed replications
    if `badrep' == 0 & "`accname'" != "" {
      mata: wooldid_bootgrab("`accname'", `r', "`obsb'", "`seaccname'")
      mata: wooldid_rirowq("`accname'", "`seaccname'", `r', "`excl'", "`aseobs'")
      if "`wdp_rowok'" != "1" local badrep 1
      else if `wdp_ncfx' > 0 mata: wooldid_bootcells("`cellacc'", `r', `wdp_ncfx', ("`seaccname'" != ""))
    }
    if `badrep' == 0 local ++ndone
    else {
      local ++nfail
      * blank the whole estimand row: a failed replication must not leak its good columns into
      * the per-estimand summaries, and the ridist packing keys on column 1
      local ec 0
      foreach ee in `estimands' {
        local ++ec
        cap matrix `res'[`r', `ec'] = .
      }
      if `wdp_mon' == 0 & 5*`nfail' >= `wdp_R' {
        local wdp_mon 1
        dis as error "x"
        if "`si'" != "off" & 5*(`wdp_R' - `r') >= `wdp_R' {
          dis as error "{p 0 4 2}Error: 20% of rerandomizations have failed to estimate. To proceed anyway, set safety(off).{p_end}"
          exit 459
        }
        dis as text "{p 0 4 2}Caution: 20% of rerandomizations have failed to estimate.{p_end}"
        dis as text "  " _continue
        local wdp_xdone 1
      }
    }
    * one mark per replication (a failed replication prints an x), with the count after
    * every 50 marks
    if `badrep' {
      if !`wdp_xdone' dis as error "x" _continue
    }
    else dis as text "." _continue
    if mod(`r', 50) == 0 dis as text " " `r' _newline "  " _continue
    * 1 when the row has just ended (a count or the monitor's caution, each followed by the
    * next row's indent), so 'done' takes no space of its own
    local wdp_eol = mod(`r', 50) == 0 | `wdp_xdone'
  }
  dis as text cond(`wdp_eol', "done", " done")
  cap drop `lnk'
  cap drop `repons'
  if `wdp_coh' cap drop `repcoh'
  frame drop `mpfr'

  * dense legacy ridist matrix (completed rows only, keyed on the legacy estimands),
  * built once from res. The per-element statistics come from the name-aligned
  * accumulator (wooldid_riwire); this matrix keeps the documented estimand-keyed shape
  local rr 0
  matrix `distname' = J(max(`ndone', 1), `: word count `estimands'', .)
  forval r = 1/`wdp_R' {
    if !missing(el("`res'", `r', 1)) {
      local ++rr
      local ec 0
      foreach ee in `estimands' {
        local ++ec
        matrix `distname'[`rr', `ec'] = el("`res'", `r', `ec')
      }
    }
  }
  matrix colnames `distname' = `estimands'

  c_local wdp_r_reps `wdp_R'
  * whether the replications rebuilt i (0 when every level of i lies inside one cluster); the
  * caller posts it under a cluster() other than i
  c_local wdp_r_rebuilt `wdp_rebuild'
  * 1 when the replications assigned cohorts (several untreated cohorts); risave() then also
  * writes the cohort columns
  c_local wdp_r_coh `wdp_coh'
  c_local wdp_r_done `ndone'
  c_local wdp_r_fail `nfail'
  c_local wdp_r_npd `wdp_npd'
  c_local wdp_r_nps `wdp_nps'
  c_local wdp_r_rng0 `wdp_rng0'
  * the accumulator row carrying the observed assignment (0 outside an enumeration);
  * wooldid_rix posts it
  c_local wdp_r_obsrow `wdp_obsrow'
  if "`asgname'" != "" {
    c_local wdp_clusvals `wdp_clusvals'
    c_local wdp_obsons `wdp_obsons'
    c_local wdp_obscoh `wdp_obscoh'
  }
end

cap prog drop wooldid_riwalk
prog def wooldid_riwalk
version 16.0
*** column-position walk on the observed run, before the replications: e(b) col k <->
*** results-matrix row (positional: e(b) is built by stacking wdidpooled + the SG blocks in
*** sglist order). excl() = 1 where the row's reported ESTIMATE is missing (the observed run
*** did not estimate that element; e(b) carries a placeholder there); aseobs() = the analytic se
*** column (hidden e(ri_ase_obs); risave() writes it as the observed se_* row). The
*** elements with excl = 0 are the ones every replication must estimate (wooldid_rirun). A
*** structural zero (estimate exactly 0, analytic se missing) keeps excl = 0: only its reported
*** randomization inference is blanked, in wooldid_riwire
  syntax , obsb(string) excl(string) aseobs(string)
  tempname wm
  matrix `wm' = e(wdidmainresults)
  local nmain = rowsof(`wm')
  local K = colsof(`obsb')
  matrix `excl' = J(1, `K', 0)
  matrix `aseobs' = J(1, `K', .)
  local sgl `e(wdid_sglist)'
  local kk 0
  forval rr = 1/`nmain' {
    local ++kk
    if `wm'[`rr', 1] >= . matrix `excl'[1, `kk'] = 1
    matrix `aseobs'[1, `kk'] = `wm'[`rr', 2]
  }
  foreach sg of local sgl {
    tempname wsg`sg'
    cap confirm matrix e(wdidsgresults_`sg')
    if _rc != 0 continue
    matrix `wsg`sg'' = e(wdidsgresults_`sg')
    forval rr = 1/`=rowsof(`wsg`sg'')' {
      local ++kk
      if `wsg`sg''[`rr', 1] >= . matrix `excl'[1, `kk'] = 1
      matrix `aseobs'[1, `kk'] = `wsg`sg''[`rr', 2]
    }
  }
  if `kk' != `K' {
    dis as error "{p 0 4 2}Error: something about your given data/specification has uncovered a novel wooldid bug; please report it with information about your situation and the following text: randomization-inference rewiring found `kk' results-matrix rows against `K' coefficient columns; the inference surfaces cannot be aligned.{p_end}"
    exit 459
  }
end

cap prog drop wooldid_riwire
prog def wooldid_riwire, eclass
version 16.0
*** rewires the reported inference surfaces to the randomization distribution. Point estimates
*** never change. Every p-value column becomes the equal-tailed randomization inference p (coverage by
*** subtraction: an element with no usable randomization distribution is blank, never analytic),
*** every interval the shift interval, the statistic column the rerandomized t-ratio under ritstat
*** (labelled t_ri) and otherwise the analytic t-statistic as the worker posted it (labelled
*** t_ana); the standard-error column is left as the worker posted it - the analytic
*** standard error (labelled se_ana). Both are blank when a typed fastnose left the
*** observed run without standard errors. A dose (ame) element whose estimate is exactly 0 with
*** no analytic standard error (a structural zero; with no standard errors at all, as under a
*** typed fastnose or a degenerate covariance, any exact 0) keeps its 0 and gets no p, interval
*** or rerandomized t, as an element the observed run did not estimate. The per-element kernel
*** and the stripe-aligned vectors are
*** posted by name; the analytic tables are kept as hidden twins
  syntax , acc(string) obsb(string) cmpb(string) excl(string) aseobs(string) [seacc(string) cmpse(string) level(real 0) m(string) orow(integer 0) done(integer 0) ts(integer 0) fn(string) gt(string) absp(string) side(string)]
  if `level' == 0 local level = c(level)
  * p-value convention code: 0 equal-tailed (default), 1 absolute add-one (riabs), 3 left
  * one-sided, 4 right one-sided (riside()); code 2 is not used
  local wdpabs = cond("`side'" == "left", 3, cond("`side'" == "right", 4, ("`absp'" != "")))
  local wdpM = cond("`m'" == "" | "`m'" == ".", ".", "`m'")
  if `ts' == 0 {
    local seacc
    local cmpse
  }

  * -------- the results matrices the two rewiring passes below fill, in the e(b) stacking
  * order (wdidpooled, then the SG blocks in sglist order). excl() and aseobs() come from
  * wooldid_riwalk, which walked the same matrices before the replications and checked the
  * row count against the e(b) columns
  tempname wm
  matrix `wm' = e(wdidmainresults)
  local nmain = rowsof(`wm')
  local sgl `e(wdid_sglist)'
  foreach sg of local sgl {
    tempname wsg`sg'
    cap confirm matrix e(wdidsgresults_`sg')
    if _rc != 0 continue
    matrix `wsg`sg'' = e(wdidsgresults_`sg')
  }

  * -------- the per-element kernel (mata): n, s_obs, p, quantiles, sd, shift interval,
  * shift se, null band at level(), live; riabs switches the p to the absolute-value
  * convention and the interval to its symmetric dual
  tempname kern
  mata: wooldid_ristat("`acc'", "`seacc'", "`obsb'", "`cmpb'", "`cmpse'", "`excl'", `level', `wdpM', `orow', `wdpabs', "`kern'")
  * a dose (ame) element that is a structural zero (an estimate of exactly 0 with no analytic
  * standard error: every dose-slope term it sums was dropped, the rule wooldid_cfxone applies
  * to the cfx dose cells) has no observed statistic to rank: its kernel column becomes what
  * wooldid_ritail returns for a missing observed statistic (the draw count, live 0, the rest
  * blank), so every surface below reports no randomization inference for it. att elements are
  * never blanked this way, so a genuine estimate of exactly 0 without a standard error keeps
  * its inference there. excl() is not changed, so the replications that completed are the same
  local obn : colfullnames `obsb'
  forval k = 1/`=colsof(`obsb')' {
    if !regexm("`: word `k' of `obn''", "(^|[:_])ame(_|$)") continue
    if `obsb'[1, `k'] == 0 & `aseobs'[1, `k'] >= . & `kern'[13, `k'] == 1 {
      forval r = 2/18 {
        matrix `kern'[`r', `k'] = .
      }
      matrix `kern'[13, `k'] = 0
    }
  }

  * -------- rewire the results matrices: col 3 = rerandomized t-ratio under ritstat, and
  * otherwise as posted (the analytic t, blank under fastnose); col 4 = randomization inference
  * p, cols 5-6 = shift interval. col 2 stays as posted (analytic se, blank under fastnose).
  * Outside ritstat an element with no usable distribution keeps cols 2 and 3 and loses 4-6.
  * `wdptsmiss' counts the estimated elements blanked under ritstat for want of
  * a usable observed analytic se
  local wdpdeg
  local wdptsmiss 0
  local wdpoff
  tempname wma
  matrix `wma' = `wm'
  local kk 0
  * KERNEL ROW MAP, used by both rewiring passes below (defined by wooldid_ristat and
  * extended by wooldid_ritail): 1 n, 2 s_obs, 3 p, 4 qlo, 5 qhi, 6 sd, 7 lb, 8 ub,
  * 9 se_shift, 10 offcentre flag, 11 bandlo, 12 bandhi, 13 live, 14-18 the tail block.
  * Row 13 gates the whole rewrite (the element has a usable distribution at all); 2, 3
  * and 7/8 fill the table; 6 and 10 drive the cautions. These subscripts are a
  * POSITIONAL contract with `out = J(18, K, .)' in wooldid_ritail: insert a row there
  * and every subscript here shifts, and because rows 1-13 all hold finite numbers the
  * result is a silently mislabelled table (the p column filled from qlo, say), not an
  * error. The rownames that would decode it are only attached far below, at
  * e(ri_kernel)
  forval rr = 1/`nmain' {
    local ++kk
    if `ts' matrix `wm'[`rr', 3] = .
    if `kern'[13, `kk'] == 1 {
      if `ts' matrix `wm'[`rr', 3] = `kern'[2, `kk']
      matrix `wm'[`rr', 4] = `kern'[3, `kk']
      matrix `wm'[`rr', 5] = `kern'[7, `kk']
      matrix `wm'[`rr', 6] = `kern'[8, `kk']
      if `kern'[6, `kk'] == 0 local wdpdeg `wdpdeg' `: word `kk' of `obn''
      if `kern'[10, `kk'] == 1 local wdpoff `wdpoff' `: word `kk' of `obn''
    }
    else {
      forval cc = 4/6 {
        matrix `wm'[`rr', `cc'] = .
      }
      if `excl'[1, `kk'] == 0 & `ts' & (`aseobs'[1, `kk'] >= . | `aseobs'[1, `kk'] <= 0) local ++wdptsmiss
    }
  }
  local wmc : colnames `wm'
  local wmc : subinstr local wmc "se" "se_ana", word
  local wdpst = cond(`ts', "t_ri", "t_ana")
  local wmc : subinstr local wmc "t" "`wdpst'", word
  local wmc : subinstr local wmc "z" "`wdpst'", word
  local wmc : subinstr local wmc "p" "p_ri", word
  * the interval columns (5 and 6, the positions filled above) keep the level the worker
  * named them with, lb<level>/ub<level> at the run's own level, and gain the _ri suffix
  local wdplb : word 5 of `wmc'
  local wdpub : word 6 of `wmc'
  local wmc : subinstr local wmc "`wdplb'" "`wdplb'_ri", word
  local wmc : subinstr local wmc "`wdpub'" "`wdpub'_ri", word
  * note the renames above are the load-bearing ones: se -> se_ana and t/z -> t_ri under
  * ritstat or t_ana otherwise are the only signal to a downstream reader that column 2 is
  * the analytic standard error and column 3 the rerandomized t-ratio or the analytic
  * t-statistic, and p_ri, lb<level>_ri and ub<level>_ri that columns 4 to 6 are the
  * randomization inference p and shift interval
  matrix colnames `wm' = `wmc'
  ereturn hidden matrix ri_analytic_mainresults = `wma'
  ereturn matrix wdidmainresults = `wm'
  foreach sg of local sgl {
    * PASS 2 of the e(b) stripe walk. `kk' is deliberately NOT reset here: it indexes
    * e(b)'s columns in the order they were stacked (the pooled block, then one block per
    * value of e(wdid_sglist)), so it must run monotonically across the main-table loop
    * and this one. This pass skips a subgroup on the tempname matrix existing, which is a
    * PROXY for wooldid_riwalk's test on e(wdidsgresults_`sg') - the two agree by
    * construction, not by contract, and the `kk' != `K'' guard that would catch a mis-walk
    * runs in wooldid_riwalk only. If they ever desync, every element from the first
    * skipped subgroup onwards takes another element's kernel column: the p-value, shift
    * interval and t-ratio are attached to the wrong coefficient, with no error and no
    * caution
    cap confirm matrix `wsg`sg''
    if _rc != 0 continue
    tempname wsa`sg'
    matrix `wsa`sg'' = `wsg`sg''
    forval rr = 1/`=rowsof(`wsg`sg'')' {
      local ++kk
      if `ts' matrix `wsg`sg''[`rr', 3] = .
      if `kern'[13, `kk'] == 1 {
        if `ts' matrix `wsg`sg''[`rr', 3] = `kern'[2, `kk']
        matrix `wsg`sg''[`rr', 4] = `kern'[3, `kk']
        matrix `wsg`sg''[`rr', 5] = `kern'[7, `kk']
        matrix `wsg`sg''[`rr', 6] = `kern'[8, `kk']
        if `kern'[6, `kk'] == 0 local wdpdeg `wdpdeg' `: word `kk' of `obn''
        if `kern'[10, `kk'] == 1 local wdpoff `wdpoff' `: word `kk' of `obn''
      }
      else {
        forval cc = 4/6 {
          matrix `wsg`sg''[`rr', `cc'] = .
        }
        if `excl'[1, `kk'] == 0 & `ts' & (`aseobs'[1, `kk'] >= . | `aseobs'[1, `kk'] <= 0) local ++wdptsmiss
      }
    }
    local wsc : colnames `wsg`sg''
    local wsc : subinstr local wsc "se" "se_ana", word
    local wsc : subinstr local wsc "t" "`wdpst'", word
    local wsc : subinstr local wsc "z" "`wdpst'", word
    local wsc : subinstr local wsc "p" "p_ri", word
    local wdplb : word 5 of `wsc'
    local wdpub : word 6 of `wsc'
    local wsc : subinstr local wsc "`wdplb'" "`wdplb'_ri", word
    local wsc : subinstr local wsc "`wdpub'" "`wdpub'_ri", word
    matrix colnames `wsg`sg'' = `wsc'
    * the hidden twin is skipped when its name would exceed 32 characters (an 11+ digit
    * subgroup value); the visible table is unaffected
    if strlen("ri_analytic_sgresults_`sg'") <= 32 ereturn hidden matrix ri_analytic_sgresults_`sg' = `wsa`sg''
    ereturn matrix wdidsgresults_`sg' = `wsg`sg''
  }

  * -------- iteffects: the cell keys are cohort-by-onset-by-relative-period, and a
  * cohort's onset is exactly what a replication reassigns, so no cell has a randomization
  * distribution; the stage-1 inference columns are blanked (never analytic under a
  * randomization-inference header) and the display note says so
  if "`gt'" != "" {
    cap confirm matrix e(iteffects)
    if _rc == 0 {
      tempname gtm
      matrix `gtm' = e(iteffects)
      local gtcn : colnames `gtm'
      local gtrn : rowfullnames `gtm'
      * columns 6-9 are se, p, lb, ub; column 5 is the estimate and is deliberately kept
      * (point estimates do not change under randinf()). The layout is defined in
      * wooldid_bootcellsx ("iteffects: cols estimate(5) se(6) p(7) lb(8) ub(9)") and the two
      * must move together: a layout change silently blanks the estimate column or, worse,
      * leaves analytic se/p/ci standing under a randomization-inference header - the exact outcome the
      * block comment above says must never happen. `gtcn'/`gtrn' are captured and re-applied
      * because st_matrix() writes a bare matrix with no stripes. Note this statement leaves a
      * global Mata object behind in the session; it is named wooldid_Mtmp rather than `M' so
      * it cannot collide with the user's own
      mata: wooldid_Mtmp = st_matrix("`gtm'"); wooldid_Mtmp[., 6..9] = J(rows(wooldid_Mtmp), 4, .); st_matrix("`gtm'", wooldid_Mtmp)
      matrix colnames `gtm' = `gtcn'
      matrix rownames `gtm' = `gtrn'
      ereturn matrix iteffects = `gtm'
      ereturn scalar ri_it_blank = 1
    }
  }

  * -------- the stripe-aligned surfaces, all colnamed like e(b)
  tempname pv ci sesh sdv nv nb cmp2 ase2 kern2
  matrix `pv' = `kern'[3, 1...]
  matrix colnames `pv' = `obn'
  ereturn matrix ri_p = `pv'
  matrix `ci' = `kern'[7..8, 1...]
  matrix colnames `ci' = `obn'
  matrix rownames `ci' = ll ul
  ereturn matrix ri_ci = `ci'
  matrix `sesh' = `kern'[9, 1...]
  matrix colnames `sesh' = `obn'
  ereturn matrix ri_se_shift = `sesh'
  matrix `sdv' = `kern'[6, 1...]
  matrix colnames `sdv' = `obn'
  ereturn matrix ri_sd = `sdv'
  matrix `nv' = `kern'[1, 1...]
  matrix colnames `nv' = `obn'
  ereturn matrix ri_n = `nv'
  matrix `nb' = `kern'[11..12, 1...]
  matrix colnames `nb' = `obn'
  matrix rownames `nb' = lo hi
  ereturn matrix ri_nullband = `nb'
  * the one-sided shares, the Monte-Carlo se of the reported p and its level()
  * Clopper-Pearson interval, by name
  tempname ptl pth pse pci
  matrix `ptl' = `kern'[14, 1...]
  matrix colnames `ptl' = `obn'
  ereturn matrix ri_p_lo = `ptl'
  matrix `pth' = `kern'[15, 1...]
  matrix colnames `pth' = `obn'
  ereturn matrix ri_p_hi = `pth'
  matrix `pse' = `kern'[16, 1...]
  matrix colnames `pse' = `obn'
  ereturn matrix ri_p_se = `pse'
  matrix `pci' = `kern'[17..18, 1...]
  matrix colnames `pci' = `obn'
  matrix rownames `pci' = lo hi
  ereturn matrix ri_p_ci = `pci'
  matrix `cmp2' = `cmpb'
  matrix colnames `cmp2' = `obn'
  ereturn matrix ri_comparator_b = `cmp2'
  if `ts' {
    tempname cmps2
    matrix `cmps2' = `cmpse'
    matrix colnames `cmps2' = `obn'
    ereturn matrix ri_comparator_se = `cmps2'
  }
  matrix `kern2' = `kern'
  matrix rownames `kern2' = n s_obs p qlo qhi sd lb ub se_shift offcentre bandlo bandhi live p_lo p_hi se_p cp_lo cp_hi
  matrix colnames `kern2' = `obn'
  ereturn hidden matrix ri_kernel = `kern2'
  matrix `ase2' = `aseobs'
  matrix colnames `ase2' = `obn'
  ereturn hidden matrix ri_ase_obs = `ase2'
  * above c(max_matdim) completed replications (Stata's limit on the rows of a matrix) the draw
  * matrices are not posted AT ALL (not truncated) - the same cap wooldid_bootwire applies to
  * e(bootdist), and documented in the help. risave() writes from the accumulators and is NOT
  * subject to it. The shell CAUTIONS when this drops the matrices; that caution, the shell's
  * e(ridist) test and this one are the same cap written three times and must move together.
  * The `cap's below mean a post that fails for any other reason also passes without a message
  if `done' <= c(max_matdim) {
    tempname pd pds
    if `ts' {
      mata: wooldid_bootdist("`acc'", "`pd'", "`seacc'", "`pds'")
      cap matrix colnames `pds' = `obn'
      cap ereturn matrix ridist_se = `pds'
    }
    else mata: wooldid_bootdist("`acc'", "`pd'")
    cap matrix colnames `pd' = `obn'
    cap ereturn matrix ridist_b = `pd'
  }
  ereturn scalar ri_level = `level'
  ereturn scalar ri_exact = (`wdpM' < .)
  * the e(b) elements only; wooldid_rijnt, which runs next, appends the flagged pairwise
  * subgroup contrast rows
  ereturn local ri_offcentre `wdpoff'
  ereturn local ri_pconv = cond(`wdpabs' == 1, "absolute", cond(`wdpabs' == 3, "left", cond(`wdpabs' == 4, "right", "equaltailed")))
  ereturn scalar ri_abs = (`wdpabs' == 1)

  * -------- header: the display reads e(wdid_vcespec) and e(wdid_fastnose). ritstat always
  * computes the analytic standard errors its t-ratios are formed with; outside it, fastnose
  * leaves them uncomputed
  if `ts' local wdphdr Analytic with Randomization Inference
  else if "`fn'" == "" local wdphdr Analytic with Randomization Inference
  else local wdphdr Not Computed (Fast Mode) with Randomization Inference
  ereturn hidden local wdid_vcespec "`wdphdr'"
  * the randomization-inference engine's covariance state. under fastnose no e(V) is posted
  * at all; otherwise the posted matrix is the analytic one, shown for reference,
  * and is not a randomization-inference quantity.
  cap confirm matrix e(V)
  local wdphasv = (_rc == 0)
  * under randinf() the posted covariance is still the analytic one the worker built - this
  * engine reposts none of its own - so if the worker's event-study splice landed, e(V) really
  * does carry blocks and the label must keep saying so
  local wdpvs0 "`e(wdid_vcvstate)'"
  ereturn hidden local wdid_vcvstate = cond(`wdphasv', cond("`wdpvs0'" == "analytic-blocks", "analytic-blocks", "analytic-diagonal"), "absent")
  * with no covariance posted the conventional variance-type names describe nothing, so clear
  * them rather than leave the analytic run's labels beside an absent e(V)
  if !`wdphasv' {
    ereturn local vce
    ereturn local vcetype
  }
  * estout reads posted e(p)/e(ci_l)/e(ci_u) ahead of anything derived from e(V) (its own bVs2
  * list), so posting them under those derivable names makes a coefficient table carry this run's
  * real randomization inference p-values and shift intervals, on every randinf() run. Without them esttab
  * and estout do not refuse: with no e(V) posted (fastnose) they print an empty
  * inference row beneath a footer asserting the numbers are there, and with the analytic e(V)
  * posted (every other run) they derive analytic p-values, intervals and stars from it,
  * beside a table whose p_ri column says otherwise. Where e(V) exists their se and t columns
  * still come from it - the se_ana column of the run's own table - as do test, lincom,
  * estimates table and r(table).
  * Nothing is invented. No e(se) is posted, because a randomization-inference run has no standard error -
  * the shift se is a different object and naming it se would be the fabrication this route
  * exists to avoid; and in fast mode no covariance is posted, so test, lincom, _se[] and estat
  * vce still refuse.
  * Read back from e() rather than reused: `pv' and `ci' were moved by their own posts.
  tempname psp psc psl psu
  cap confirm matrix e(ri_p)
  if _rc == 0 {
    matrix `psp' = e(ri_p)
    * e(ri_p) is row 3 of the kernel and carries its "r3" rowname; a 1 x K matrix posted
    * under the name p should say p, since a user reads it with matrix list
    matrix rownames `psp' = p
    ereturn matrix p = `psp'
  }
  cap confirm matrix e(ri_ci)
  if _rc == 0 {
    matrix `psc' = e(ri_ci)
    if rowsof(`psc') >= 2 {
      matrix `psl' = `psc'[1, 1...]
      matrix `psu' = `psc'[2, 1...]
      ereturn matrix ci_l = `psl'
      ereturn matrix ci_u = `psu'
    }
  }
  ereturn hidden local wdid_fastnose ""

  * -------- cautions (estimation-time)
  if `wdptsmiss' > 0 wooldid_lead dis as text "{p 0 4 2}Caution: `wdptsmiss' coefficient(s) have no valid analytic standard error, so ritstat inference cannot be used for these.{p_end}"
  if "`wdpdeg'" != "" wooldid_lead dis as text "{p 0 4 2}Caution: the randomization distribution is degenerate for: `wdpdeg'.{p_end}"
  * keep this caution on the mechanism: a worked example attached to a caution outlives the
  * condition that motivated it, so do not add one unless it is one you have just measured
  if "`wdpoff'" != "" wooldid_lead dis as text "{p 0 4 2}Caution: the randomization distribution is not centred at zero for: `wdpoff'; their shift intervals are left blank.{p_end}"
end

cap prog drop wooldid_rijnt
prog def wooldid_rijnt, eclass
version 16.0
*** the randomization-inference across-subgroup equality tests and pairwise
*** subgroup contrasts. The equality tests are
*** one-sided upper-tail randomization tests of W = d' S^-1 d on a FIXED metric S, the
*** randomization-distribution covariance of the relevant coefficient draws (replications plus the
*** comparator row, listwise complete), so they exist in both the coefficient and the
*** t-ratio modes and consume no per-replication covariance. Contrasts are rerandomized as
*** coefficient differences in both modes. Names mirror the analytic surface so the display
*** prints them unchanged; every analytic p-value, interval and equality test the observed run
*** posted is overwritten or blanked, and the contrasts keep their analytic standard error and,
*** outside ritstat, their analytic t-statistic
*** obsb() and aseobs() are read only to find the structural-zero dose elements left out of
*** this surface (see below): every statistic on it (W_obs in riqf, s_obs in
*** ripw) comes from cmpb(), the comparator, which is the observed e(b). Under an
*** enumeration wooldid_rirun fills the observed assignment's row from it, so the exact
*** test's "the observed value is a member of the reference set" property holds BITWISE. The
*** pairwise block anchors its shift interval on the displayed difference read out of
*** e(pwsgs), which is still analytic here because wooldid_riwire does not touch it
*** (wooldid_bootjnt states the same for its own read of e(pwsgs)); p ranks the comparator
*** difference
  syntax , acc(string) obsb(string) cmpb(string) excl(string) aseobs(string) [level(real 0) m(string) orow(integer 0) ts(integer 0) absp(string) side(string)]
  if `level' == 0 local level = c(level)
  * p-value convention code: 0 equal-tailed (default), 1 absolute add-one (riabs), 3 left
  * one-sided, 4 right one-sided (riside()); code 2 is not used
  local wdpabs = cond("`side'" == "left", 3, cond("`side'" == "right", 4, ("`absp'" != "")))
  local wdpM = cond("`m'" == "" | "`m'" == ".", ".", "`m'")
  * the elements left out of this surface: those the observed run did not estimate (excl()),
  * and the dose (ame) elements that are structural zeros (an estimate of exactly 0 with no
  * analytic standard error, read from obsb() and aseobs()), which wooldid_riwire reports with
  * no randomization inference: a contrast or equality test over one would test the other
  * levels against a 0 that was never estimated. excl() itself is not changed
  tempname wdpx
  matrix `wdpx' = `excl'
  local obn : colfullnames `obsb'
  forval k = 1/`=colsof(`obsb')' {
    if !regexm("`: word `k' of `obn''", "(^|[:_])ame(_|$)") continue
    if `obsb'[1, `k'] == 0 & `aseobs'[1, `k'] >= . matrix `wdpx'[1, `k'] = 1
  }
  tempname wm
  matrix `wm' = e(wdidmainresults)
  local nmain = rowsof(`wm')
  local sgl `e(wdid_sglist)'
  local ncaut 0
  local wdpprec 0

  * -------- per-column (eq, name, sg) metadata via the positional walk, and the relyr of the pooled rows
  * ALIGNMENT CONTRACT: slot k of this walk IS column k of `acc'. That holds because the
  * accumulator is built with colnames = colfullnames of e(b) (wooldid_rirun) and e(b)
  * stacks wdidpooled then the subgroup blocks in e(wdid_sglist) order - the order walked
  * here. Every Mata call below (riqf, ripw) indexes
  * `acc' BY POSITION with these k's, so a walk that slips by one is a wrong number, not
  * an error. This program carries no check of its own on purpose: wooldid_riwalk runs
  * the identical walk on the observed run before the replications and hard-aborts with
  * error 459 on any mismatch.
  * A test over an element the observed run did not estimate (excl() = 1) or a structural-zero
  * dose element (both marked in `wdpx') is not formed: that element is left out of inference,
  * so every test that includes it is skipped silently, and a pairwise contrast on it is left
  * blank
  local kk 0
  local rnames : rowfullnames `wm'
  foreach rn of local rnames {
    local ++kk
    gettoken eqn nmn : rn, parse(":")
    local nmn = subinstr("`nmn'", ":", "", 1)
    local wdpeq`kk' `eqn'
    local wdpnm`kk' `nmn'
    local wdpsg`kk' .
    local wdprl`kk' = `wm'[`kk', 7]
    if "`eqn'" == "pretreatment" | `wdprl`kk'' < 0 local wdpprec 1
  }
  foreach sg of local sgl {
    tempname wsg
    * the `cap confirm' guards the trap wooldid_bootjnt documents at its own walk: a bare
    * `matrix X = e(namethatdoesnotexist)' fabricates a 1x1 missing matrix instead of
    * failing. The `continue' below is NOT a benign skip - the accumulator still carries
    * that subgroup's columns, so every later k would be shifted onto the wrong ones - it
    * is unreachable in practice only because of riwalk's error 459 (see above)
    cap confirm matrix e(wdidsgresults_`sg')
    if _rc != 0 continue
    matrix `wsg' = e(wdidsgresults_`sg')
    local rnames : rowfullnames `wsg'
    foreach rn of local rnames {
      local ++kk
      gettoken eqn nmn : rn, parse(":")
      local nmn = subinstr("`nmn'", ":", "", 1)
      local wdpeq`kk' `eqn'
      local wdpnm`kk' `nmn'
      local wdpsg`kk' `sg'
    }
  }
  local K `kk'
  ereturn scalar ri_precaveat = `wdpprec'

  * -------- across-subgroup equality (allsgssame): chain contrast over the subgroup
  * level columns of each estimand. Every name the worker can post is walked so that no
  * analytic value survives under a randomization-inference header
  if `: word count `sgl'' > 1 {
    foreach it in att att_it att_i att_itime ame ame_it ame_i ame_itime {
      foreach pre in "" "pre_" {
        local eqwant = cond("`pre'" == "", "main", "pretreatment")
        local cols
        local ok 1
        foreach sg of local sgl {
          local found
          forval k = 1/`K' {
            if "`wdpeq`k''" == "`eqwant'" & "`wdpnm`k''" == "`it'" & "`wdpsg`k''" == "`sg'" local found `k'
          }
          if "`found'" == "" local ok 0
          else local cols `cols' `found'
        }
        local jp .
        foreach k of local cols {
          if el(`wdpx', 1, `k') != 0 local ok 0
        }
        if `ok' {
          local mm : word count `cols'
          tempname Cm Wr
          matrix `Cm' = J(`mm'-1, `mm', 0)
          forval j = 1/`=`mm'-1' {
            matrix `Cm'[`j', `j'] = 1
            matrix `Cm'[`j', `j'+1] = -1
          }
          local jn 0
          local jw .
          mata: wooldid_riqf("`acc'", "`cmpb'", "`cols'", "`Cm'", `wdpM', `orow', "jp", "jn", "jw", "`Wr'")
          if `jp' < . {
            ereturn scalar joint_`pre'`it'_allsgssame = `jp'
            matrix colnames `Wr' = joint_`pre'`it'_allsgssame
            tempname Wo
            matrix `Wo' = J(1, 1, `jw')
            matrix colnames `Wo' = joint_`pre'`it'_allsgssame
            if "`wdpsw'" == "" {
              tempname swall swobs
              matrix `swall' = `Wr'
              matrix `swobs' = `Wo'
              local wdpsw 1
            }
            else {
              matrix `swall' = `swall', `Wr'
              matrix `swobs' = `swobs', `Wo'
            }
          }
        }
        if `jp' >= . & "`e(joint_`pre'`it'_allsgssame)'" != "" ereturn scalar joint_`pre'`it'_allsgssame = .
      }
    }
    if "`wdpsw'" != "" {
      ereturn matrix ri_sgW = `swall'
      ereturn matrix ri_sgWobs = `swobs'
    }
  }

  * -------- pairwise subgroup contrasts: coefficient differences in both modes
  cap confirm matrix e(pwsgs)
  if _rc == 0 {
    tempname pw pwa pk o1
    matrix `pw' = e(pwsgs)
    matrix `pwa' = `pw'
    local prn : rowfullnames `pw'
    local npw : word count `prn'
    matrix `pk' = J(18, `npw', .)
    local rr 0
    local pwunmapped 0
    local pwoff
    local wdpnop `e(wdid_sgnopre)'
    local wdpnopr `e(wdid_sgnoprerow)'
    foreach rn of local prn {
      local ++rr
      gettoken eqn nmn : rn, parse(":")
      local nmn = subinstr("`nmn'", ":", "", 1)
      local ispre = strpos("`eqn'", "pre") > 0
      local item = subinstr("`eqn'", "pre", "", 1)
      local item = subinstr("`item'", "_", "", 1)
      if !`ispre' local item `eqn'
      local eqwant = cond(`ispre', "pretreatment", "main")
      local ok 0
      if regexm("`nmn'", "^([0-9]+)(bn?)?vs([0-9]+)(bn?)?([.].*)?$") {
        local sga = regexs(1)
        local sgb = regexs(3)
        local ka
        local kb
        forval k = 1/`K' {
          if "`wdpeq`k''" == "`eqwant'" & "`wdpnm`k''" == "`item'" & "`wdpsg`k''" == "`sga'" local ka `k'
          if "`wdpeq`k''" == "`eqwant'" & "`wdpnm`k''" == "`item'" & "`wdpsg`k''" == "`sgb'" local kb `k'
        }
        * ok = 2: a level the observed run did not estimate, left out of inference (a
        * structural-zero dose level is left out the same way, below)
        if "`ka'" != "" & "`kb'" != "" {
          if el(`excl', 1, `ka') != 0 | el(`excl', 1, `kb') != 0 local ok 2
        }
        * a level with no column at all is left out the same way when its subgroup table
        * withheld that pre-treatment row (e(wdid_sgnopre): every row, or the ame row of an
        * ame item, as when the ame block is voided); any other missing level stays ok = 0
        else if `ispre' {
          local ok 2
          foreach s in `=cond("`ka'" == "", "`sga'", "")' `=cond("`kb'" == "", "`sgb'", "")' {
            local wdpnp : list posof "`s'" in wdpnop
            local wdpnr
            if `wdpnp' > 0 local wdpnr : word `wdpnp' of `wdpnopr'
            if !("`wdpnr'" == "all" | ("`wdpnr'" == "ame" & strpos("`item'", "ame") == 1)) local ok 0
          }
        }
        if "`ka'" != "" & "`kb'" != "" & `ok' == 0 {
          mata: wooldid_ripw("`acc'", "`cmpb'", `ka', `kb', st_matrix("`pw'")[`rr', 1], `level', `wdpM', `orow', `wdpabs', "`o1'")
          * a structural-zero dose level (marked in `wdpx'): ok = 2, and the kernel's result is
          * not used. The kernel still runs, because it sorts the draws, which advances Stata's
          * sort random-number state (c(sortrngstate)): skipping it would change how every later
          * tied sort orders its rows, the saved plot data among them
          if el(`wdpx', 1, `ka') != 0 | el(`wdpx', 1, `kb') != 0 local ok 2
          else {
            matrix `pk'[1, `rr'] = `o1'
            local ok 1
          }
        }
      }
      * under ritstat column 3 (t/z) is blanked and renamed t_ri below: contrasts are
      * rerandomized as COEFFICIENT DIFFERENCES in both modes (see the program header), so
      * there is no rerandomized t to report - unlike the main table, whose column 3 does
      * carry one (wooldid_riwire). Otherwise it keeps the analytic t-statistic as posted and
      * is renamed t_ana, as in wooldid_riwire
      if `ts' matrix `pw'[`rr', 3] = .
      * `pk' is read by RAW ROW INDEX: 13 is the liveness flag, 3 is p, 7 and 8 are the
      * interval endpoints, 10 the off-centre flag. The layout is defined by wooldid_ritail
      * (rows 1-13 in its header, rows 14-18 where they are appended); the J(18, ...)
      * allocation above and the eighteen-name `matrix rownames `pk'' below must track that
      * kernel
      if `ok' == 1 & `pk'[13, `rr'] == 1 {
        matrix `pw'[`rr', 4] = `pk'[3, `rr']
        matrix `pw'[`rr', 5] = `pk'[7, `rr']
        matrix `pw'[`rr', 6] = `pk'[8, `rr']
        if `pk'[10, `rr'] == 1 local pwoff `pwoff' `rn'
      }
      else {
        forval cc = 4/6 {
          matrix `pw'[`rr', `cc'] = .
        }
        if `ok' == 0 local ++pwunmapped
      }
    }
    local pwc : colnames `pw'
    local pwc : subinstr local pwc "se" "se_ana", word
    local wdpst = cond(`ts', "t_ri", "t_ana")
    local pwc : subinstr local pwc "t" "`wdpst'", word
    local pwc : subinstr local pwc "z" "`wdpst'", word
    local pwc : subinstr local pwc "p" "p_ri", word
    * the interval columns (5 and 6, filled above) already carry the level the worker named
    * them with, lb<level>/ub<level>, and gain the _ri suffix, as in wooldid_riwire
    local wdplb : word 5 of `pwc'
    local wdpub : word 6 of `pwc'
    local pwc : subinstr local pwc "`wdplb'" "`wdplb'_ri", word
    local pwc : subinstr local pwc "`wdpub'" "`wdpub'_ri", word
    matrix colnames `pw' = `pwc'
    ereturn hidden matrix ri_analytic_pwsgs = `pwa'
    ereturn matrix pwsgs = `pw'
    matrix rownames `pk' = n s_obs p qlo qhi sd lb ub se_shift offcentre bandlo bandhi live p_lo p_hi se_p cp_lo cp_hi
    matrix colnames `pk' = `prn'
    ereturn matrix ri_pwsgs_kernel = `pk'
    * a contrast whose null draws are not centred at zero has had its shift interval blanked
    * (wooldid_ritail), as an e(b) element does in wooldid_riwire; its full e(pwsgs) row
    * name (eq:JvsK) is appended to the e(ri_offcentre) that wooldid_riwire has already
    * posted, so that macro names it too
    if "`pwoff'" != "" {
      local wdpoffall `e(ri_offcentre)' `pwoff'
      local wdpoffall : list retokenize wdpoffall
      ereturn local ri_offcentre `wdpoffall'
    }
    if `pwunmapped' > 0 {
      local ++ncaut
      local wdpc`ncaut' `pwunmapped' pairwise subgroup contrast row(s) could not be reported due to an unexpected bug in wooldid, possibly related to the values used to identify subgroups
    }
  }

  forval cc = 1/`ncaut' {
    wooldid_lead dis as text "{p 0 4 2}Caution: `wdpc`cc''.{p_end}"
  }
end

cap prog drop wooldid_ricellsx
prog def wooldid_ricellsx, eclass
version 16.0
  * rewires every e(cfx*) matrix to randomization inference from the cell accumulators:
  * p = the comparator cell ranked among the replications' cells, interval = the shift
  * interval about the displayed cell; studentized by the cell standard errors under
  * ritstat. Every plot matrix that reaches this program bins on something the
  * replications leave fixed: wooldid_rictl refuses makecfxplots with the lattice types
  * whose bins move with the assignment
  syntax , cell(string) cell0(string) [ncfx(integer 0) done(integer 0) names(string) level(real 0) m(string) orow(integer 0) ts(integer 0) absp(string) side(string)]
  if `level' == 0 local level = c(level)
  * p-value convention code: 0 equal-tailed (default), 1 absolute add-one (riabs), 3 left
  * one-sided, 4 right one-sided (riside()); code 2 is not used
  local wdpabs = cond("`side'" == "left", 3, cond("`side'" == "right", 4, ("`absp'" != "")))
  local wdpM = cond("`m'" == "" | "`m'" == ".", ".", "`m'")
  * the `mata:' one-liner in the loop below leaves a global Mata object behind; it is named
  * wooldid_Mtmp rather than `M' so it cannot collide with a user's own - see the same note in
  * wooldid_bootcellsx
  * cells resting on fewer draws than the completed replications, summed over the matrices
  local wdpcsh 0
  local wdpcmn .
  forval c = 1/`ncfx' {
    local nm : word `c' of `names'
    cap confirm matrix e(`nm')
    if _rc != 0 continue
    * six columns is the transposed r(table) layout (1 b, 2 se, 3 t, 4 pvalue, 5 ll,
    * 6 ul) that the 1, 2, 4, 5, 6 arguments to wooldid_ricellwire below index. Under
    * randinf() the worker keeps that shape even under cfxplotnose or fastnose (missing-padded)
    * precisely so this rewiring has columns to fill, and under ritstat wooldid_validate drops
    * cfxplotnose, so the cell standard errors the studentized fill divides by are there.
    * CAUTION: this skip is silent. A matrix skipped here keeps its cells analytic under a
    * randomization-inference header with nothing said
    if colsof(e(`nm')) < 6 continue
    cap confirm matrix `cell'_cfx`c'
    if _rc != 0 continue
    tempname cf cfa
    matrix `cf' = e(`nm')
    matrix `cfa' = `cf'
    mata: wooldid_ricellwire("`cf'", "`cell'_cfx`c'", "`cell0'_cfx`c'", "`=cond(`ts', "`cell'_cfx`c'se", "")'", "`=cond(`ts', "`cell0'_cfx`c'se", "")'", 1, 2, 4, 5, 6, `level', `wdpM', `orow', `wdpabs', `done')
    local wdpcsh = `wdpcsh' + `wdpcshort'
    local wdpcmn = min(`wdpcmn', `wdpcmin')
    mata: wooldid_Mtmp = st_matrix("`cf'"); wooldid_Mtmp[., 3] = (`ts' ? wooldid_Mtmp[., 1] :/ wooldid_Mtmp[., 2] : J(rows(wooldid_Mtmp), 1, .)); st_matrix("`cf'", wooldid_Mtmp)
    * the worker's original column names are restored, so e(cfx*) column 2 ships under the
    * plain name "se" while holding the ANALYTIC standard error beside a randomization inference p and
    * a randomization-inference shift interval (wooldid_ricellwire leaves that column as posted).
    * This is the one randomization-inference surface that does not rename it to se_ana - the
    * pairwise block above and wooldid_riwire both do - because these column names are
    * consumed by wooldid_cfxplots and by marginsplot-shaped downstream code that expects
    * the r(table) names b/se/t/pvalue/ll/ul
    matrix colnames `cf' = `: colnames e(`nm')'
    matrix rownames `cf' = `: rowfullnames e(`nm')'
    ereturn matrix `nm' = `cf'
    if strlen("ri_analytic_`nm'") <= 32 ereturn hidden matrix ri_analytic_`nm' = `cfa'
    * the cell draws and the comparator cells, keyed by cell, so every cell p and
    * interval is reconstructable from e() (row 1 of ricmp_* is the comparator)
    * each twin pair is guarded by its own prefix length (coefficient twins at 7
    * characters, se twins at 9): a 24-25 character cfx name keeps ridist_/ricmp_
    * and loses only the se twins
    if strlen("ridist_`nm'") <= 32 {
      tempname cd cd0
      matrix `cd' = `cell'_cfx`c'
      matrix `cd0' = `cell0'_cfx`c'
      cap ereturn hidden matrix ridist_`nm' = `cd'
      cap ereturn hidden matrix ricmp_`nm' = `cd0'
    }
    if `ts' & strlen("ridistse_`nm'") <= 32 {
      tempname cds cds0
      matrix `cds' = `cell'_cfx`c'se
      matrix `cds0' = `cell0'_cfx`c'se
      cap ereturn hidden matrix ridistse_`nm' = `cds'
      cap ereturn hidden matrix ricmpse_`nm' = `cds0'
    }
  }
  if `wdpcsh' > 0 wooldid_lead dis as text "{p 0 4 2}Caution: `wdpcsh' continuous-treatment plot cell(s) are based on fewer than the number of completed rerandomizations (as few as `wdpcmn').{p_end}"
end

cap prog drop wooldid_risave
prog def wooldid_risave
version 16.0
  * risave(): write the replication accumulator to <file>.dta in the working directory
  * (the bootsave() layout: _rep 0 = observed estimates, 1..R = replications, failed ones
  * all-missing; se_* under ritstat) plus one onset_<cluster> column per cluster holding
  * the onset that cluster carried in each replication (row 0: the observed onset, as the
  * design reads it, so an onset after the last period is missing there). When the
  * replications assigned cohorts (several untreated cohorts), also one cohort_<cluster>
  * column per cluster holding the cohort code it carried (row 0: the observed cohort)
  syntax , file(string) acc(string) obsb(string) [seacc(string) aseobs(string) asg(string) clusvals(string) obsons(string) cohasg(string) obscoh(string) seed(string) rng(string) replace]
  local fn `file'
  if lower(substr("`fn'", -4, 4)) == ".dta" local fn = substr("`fn'", 1, strlen("`fn'") - 4)
  if strpos("`fn'", "/") | strpos("`fn'", "\") | "`fn'" == "" {
    dis as error "{p 0 4 2}Error: risave() takes a plain file name (no directory part); the file is written to the current working directory.{p_end}"
    exit 198
  }
  cap confirm file "`fn'.dta"
  if _rc == 0 & "`replace'" == "" {
    dis as error "{p 0 4 2}Error: risave(`fn') - `fn'.dta already exists in the working directory; specify risave(`fn', replace) to overwrite it.{p_end}"
    exit 602
  }
  tempname psf
  cap frame drop `psf'
  frame create `psf'
  cap noi frame `psf' {
    mata: wooldid_bootsavemk("`acc'", "`obsb'", "`seacc'", "`aseobs'")
    if "`asg'" != "" mata: wooldid_risaveasg("`asg'", "`clusvals'", "`obsons'")
    if "`cohasg'" != "" mata: wooldid_risaveasg("`cohasg'", "`clusvals'", "`obscoh'", "cohort_")
    char _dta[wooldid_engine] "randinf"
    char _dta[wooldid_seed] "`seed'"
    char _dta[wooldid_rngstate] "`rng'"
    label var _rep "rerandomization (0 = observed estimates)"
    qui save "`fn'.dta", replace
  }
  local wdpsrc = _rc
  cap frame drop `psf'
  * CAUTION, NOT FATAL - the twin of the bootsave conversion above, for the reasons given
  * there, and like it this prints nothing: its line is handed back in wdp_save_l1 and
  * the caller prints it below the result tables.
  if `wdpsrc' != 0 {
    c_local wdp_save_l1 "Caution: risave(`fn') could not save the file (rc=`wdpsrc')."
  }
  else {
  c_local wdp_save_l1 "risave(): the randomization-inference draws were written to `fn'.dta."
  }
  c_local wdp_save_rc `wdpsrc'
end




cap prog drop wooldid_bootrun
prog def wooldid_bootrun
version 16.0
*** bootstrap engine: builds the cluster map frame, generates the Dirichlet draw matrix (mata,
*** rwgen-bitwise arithmetic), runs the rep loop as nested fastnose wooldid calls under
*** reweighted [aw/pw], and accumulates the full rep e(b) vectors name-aligned into the
*** caller's matrix.
*** bayes semantics: cluster c draws Dirichlet(1,...,1) mass draw_c, and every row of the
*** cluster is multiplied by draw_c (cluster total = W_c * draw_c, Rubin's cluster Bayesian
*** bootstrap, centred on the observation-weighted estimand). The rwgen priorpowers(-n_c)
*** oracle is its weights times n_c.
  syntax , [mode(string) reid reps(integer 0) obsb(string) accname(string) y(varname) i(varname) t(varname) ttrevar(varname) clus(varlist) rseed(string) repopts(string asis) repopts2(string asis) wtype(string) wexp(string) ifr(string asis) pois(string) qmask(string) si(string) cellacc(string) wmat(string) jkacc(string) ct(string)]

  * sample concept: user-if sample + nonmissing cluster (rirun byte-parallel)
  tempvar smp
  if `"`ifr'"' != "" {
    qui gen byte `smp' = ((`ifr') == 1)
    qui replace `smp' = 0 if `smp' >= .
  }
  else qui gen byte `smp' = 1
  * observation-level bootstrap: cluster := observation (a unique row id)
  tempvar obsclus
  local clusv `clus'
  if "`clusv'" == "" {
    qui gen double `obsclus' = _n
    local clusv `obsclus'
  }
  qui replace `smp' = 0 if missing(`clusv')
  * the resampling sample concept is the estimation sample. A row the observed fit dropped -
  * by wooldid's own deterministic markout (missing y, missing controls, a missing dose, a
  * zero or missing weight, a unit that never observes its reference period, a cohort
  * treated before the window opens) or by the estimator itself (a singleton fixed-effect
  * group, ppmlhdfe separation) - cannot enter any replication: the replication re-applies
  * the same markout, and on the count leg it never even gets a weight, since basew is
  * missing off smp. Such a row must therefore not decide the nesting regime below, must not
  * mint a resampling cluster, and must not set n_c. Every downstream quantity already reads
  * smp, so this one line carries the rest: wdb_C becomes the live resampling-cluster count,
  * the nesting predicate is computed on the rows the estimator used, the re-id frame stops
  * carrying rows the replication would only drop again.
  * The worker builds this marker before the fastcollapse preserve and posts it after the
  * restore, so it is a marker on the caller's original rows and is live here: the bootstrap
  * block stores e() but does not clear it.
  tempvar wdbes
  cap qui gen byte `wdbes' = e(sample)
  local wdbesrc = _rc
  if `wdbesrc' == 0 {
    qui count if `wdbes' == 1
    if r(N) == 0 local wdbesrc 2000
  }
  if `wdbesrc' != 0 {
    dis as error "{p 0 4 2}Error: something about your given data/specification has uncovered a novel wooldid bug; please report it with information about your situation and the following text: bootstrap() could not read the estimation sample from the observed fit.{p_end}"
    exit 459
  }
  * != 1, not == 0: e(sample) is a byte marker on the rows in memory, and this also
  * catches a marker that came back missing
  qui replace `smp' = 0 if `wdbes' != 1

  * base weight, materialized once (reghdfe rejects weight expressions - measured)
  tempvar basew
  if "`wexp'" != "" qui gen double `basew' = (`wexp') if `smp'
  else qui gen double `basew' = 1 if `smp'

  * map frame: one row per cluster with n_c, the cluster's row count; wooldid_bootdw reads
  * its row count as the number of clusters.
  * frozen generation-time row ids (frlink re-sorts the linked frame)
  tempname mbfr
  frame put `clusv' `basew' if `smp', into(`mbfr')
  frame `mbfr' {
    qui bysort `clusv': gen double __wdbn = _N
    qui bysort `clusv': keep if _n == 1
    qui sort `clusv'
    qui gen double __wdbdraw = .
    qui gen long __wdbrow = _n
    local wdb_C = _N
  }
  if `wdb_C' < 2 {
    dis as error "{p 0 4 2}Error: bootstrap() requires at least 2 clusters.{p_end}"
    exit 459
  }
  * the nesting regime of the physical re-identification leg.
  * `i' is an estimand-definition choice (which cohorts the effects average over) and cluster()
  * is a claim about dependence and assignment; they are orthogonal, so a cluster finer than -
  * or cross-cutting - `i' is a legitimate specification and the leg must handle both. Which of
  * its two rules applies is decided here, on the same `smp' the resample itself runs on, rather
  * than being passed down from the parse-time screen in wooldid_bootctl: a predicate computed
  * on a separately built sample concept could silently disagree with the rows bsample actually
  * sees, and the whole point of the branch is that the two rules are not interchangeable (see
  * the leg below).
  *   wdb_nest 1 - every i lies wholly inside one cluster. __wdbnewi = group(__wdbns, i)
  *                mints one fresh unit per drawn copy, so a twice-drawn cluster brings
  *                its cells twice and the equal-cell weighting counts them twice.
  *   wdb_nest 0 - the cluster is finer than, or cross-cutting, i. Keeping i is then the
  *                rule: re-identifying would split a unit that straddles two clusters
  *                into two units in every replication, drawn or not, silently turning
  *                the unit fixed effects into per-(cluster, unit) effects.
  * Unclustered (clusv is the row id) is the keep-i regime by construction, and is flagged as
  * such without computing anything: the resampling unit is the observation, so re-identifying
  * by draw would fragment every unit into single-period units.
  * The `if `smp'' on both the gegen and the assert is load-bearing, not tidiness. `smp' is
  * exactly the row set the leg keeps before it draws (`qui keep if `smp'' below), so the
  * predicate is computed on the rows bsample actually sees. Evaluated on the raw frame instead,
  * a cluster that nests i within the sample but straddles two i's only through rows the sample
  * excludes would be misclassified as non-nesting, and a strictly coarser cluster - the case
  * where group(__wdbns, i) is doing real work, since at cluster() == i it degenerates to the
  * drawn id alone - would silently take the keep-i rule and collapse att_i's composition
  * variance
  local wdb_nest 0
  if "`reid'" != "" & "`clus'" != "" {
    tempvar wdbcmin wdbcmax
    qui gegen double `wdbcmin' = min(`clusv') if `smp', by(`i')
    qui gegen double `wdbcmax' = max(`clusv') if `smp', by(`i')
    cap assert `wdbcmin' == `wdbcmax' if `smp'
    local wdb_nest = (_rc == 0)
    drop `wdbcmin' `wdbcmax'
  }
  * the shell posts the regime as e(boot_reid), and e(boot_covsub) only in the nesting regime,
  * the one regime in which the covariate rewrite to the fresh unit code is live
  c_local wdb_nest `wdb_nest'
  * whether no replication can leave a reference pool without dose variation, so that the
  * replications may skip the screens (wooldid_refatom; ct() is empty when none would run).
  * wdb_refok is the verdict, read by every leg; wdb_refskip is what the resampling legs
  * read, which bayes may also turn on after its first replication (see the loop)
  local wdb_refok 0
  if "`ct'" != "" & "`clus'" != "" & "${WOOLDID_REFNOSKIP}" == "" {
    wooldid_refatom , ct(`ct') clus(`clusv') ivar(`i') tvar(`t') ttrevar(`ttrevar') ifs(`smp' == 1) phys(`=("`reid'" != "")') `=cond("`si'" == "off", "onset", "")'
    local wdb_refok `wdrefok'
  }
  local wdb_refskip `wdb_refok'
  * the resample itself, one row per replication and one column per cluster (map-frame order)
  * - Dirichlet multipliers under bayes, multiplicities under standard - kept for bootsave(),
  * the only reader: the shell passes wmat() only under bootsave(), and without it nothing is
  * allocated or written. only under cluster(): observation resampling would mean one column
  * per observation
  local wdb_dow = ("`wmat'" != "" & "`clus'" != "")
  if `wdb_dow' {
    matrix `wmat' = J(`reps', `wdb_C', .)
    frame `mbfr': mata: wooldid_bootwnames("`wmat'", "`clusv'")
  }

  * draws. bayes: C x R Dirichlet matrix up front - per-rep (outer) per-cluster-
  * ascending (inner) Gamma draws from the seeded mt64 stream, the exact rwgen bayes
  * consumption order; row multiplier = g/colsum. standard: draws happen
  * INSIDE the rep loop (one bsample per rep - the official bootstrap prefix's
  * consumption sequence, so same-seed runs are comparable; nested wooldid calls
  * leave c(rngstate) untouched, measured)
  if "`rseed'" != "" set seed `rseed'
  * the RNG state before the first draw, posted as e(boot_rngstate) and written into
  * bootsave() files, so a run is replayable from e() alone
  local wdb_rng0 = c(rngstate)
  tempname wdbdrawm
  if "`mode'" == "bayes" mata: wooldid_bootdw("`mbfr'", `reps', "`wdbdrawm'")
  * every Dirichlet mass strictly positive: no cluster leaves any bayes replication
  local wdb_dpos 0
  if "`mode'" == "bayes" & "${WOOLDID_REFNOSKIP}" == "" mata: st_local("wdb_dpos", strofreal(min(st_matrix("`wdbdrawm'")) > 0))

  * rep command line
  local wtif
  local wtype2 `wtype'
  if "`wtype2'" == "" local wtype2 = cond("`pois'" != "", "pweight", "aweight")
  local repcall `y' `i' `t' `ttrevar'
  tempvar repw lnk drawv

  * the user's own weight and if() clause, carried onto every copy by the re-id leg
  local wtif0
  if "`wtype'" != "" local wtif0 [`wtype'=`wexp']
  if `"`ifr'"' != "" local wtif0 `wtif0' if (`ifr')
  * the observed run's column set, which stripes the coefficient and
  * jackknife accumulators below
  local wdbnames0 : colfullnames `obsb'

  * accumulation matrix: R x K over the observed column set
  local wdb_K = colsof(`obsb')
  matrix `accname' = J(`reps', `wdb_K', .)
  matrix colnames `accname' = `wdbnames0'
  * cell-level accumulators (iteffects rows keyed by i|onset|relyr; each cfx matrix keyed by
  * its row names). `cellacc' is a prefix; the matrices are `cellacc'_gt and
  * `cellacc'_cfx<k>, with a name map in the locals returned to the shell.
  * the keys are minted from the observed run's cell tables, the same tables
  * wooldid_bootcellwire rewires after the loop
  local wdb_ncfx 0
  if "`cellacc'" != "" {
    cap confirm matrix e(iteffects)
    if _rc == 0 {
      mata: wooldid_bootcellkeys("e(iteffects)", "`cellacc'_gt", `reps', 1)
    }
    foreach cm in `e(wdid_cfxmats)' {
      cap confirm matrix e(`cm')
      if _rc != 0 continue
      local ++wdb_ncfx
      mata: wooldid_bootcellkeys("e(`cm')", "`cellacc'_cfx`wdb_ncfx'", `reps', 0)
      local wdb_cfxname`wdb_ncfx' `cm'
    }
  }
  c_local wdb_ncfx `wdb_ncfx'
  forval kk = 1/`wdb_ncfx' {
    c_local wdb_cfxname`kk' `wdb_cfxname`kk''
  }

  qui frlink m:1 `clusv', frame(`mbfr') generate(`lnk')
  local ndone 0
  local nfail 0
  local wdb_mon 0
  local wdb_eol 0
  * the progress lines open with one blank line, below the command line or below the message
  * block, and the message block's lead blank line (wooldid_lead) is spent here
  global WOOLDID_LEAD
  dis as text " "
  dis as text "Bootstrap replicates (`reps'): " _continue
  tempname wdbcf wdbrf
  * the nested-replication idiom (nobreak / stash _rc / re-raise) is used by every nested call
  * in this program and is explained in full in wooldid_rirun. The two parts that matter
  * most here: the nobreak is what guarantees WOOLDID_REPMODE is cleared even on a user
  * Break, and the `if _rc == 1' re-raise is what stops a Ctrl-Break being tallied as just
  * another failed replication and the loop running on to completion, producing inference
  * the user believed they had cancelled
  forval r = 1/`reps' {
    * time replications 1-5 and print a projection for the run (uses Stata timer 100 for the
    * duration of those five replications)
    if `r' == 1 & `reps' > 5 {
      timer clear 100
      timer on 100
    }
    if `r' == 6 {
      timer off 100
      qui timer list 100
      local wdb_proj = r(t100)/5*(`reps' + cond("`jkacc'" != "", `wdb_C', 0))
      timer clear 100
      * no "." in the text: the dots line is counted by tests and by eye
      local wdb_ptxt = cond(`wdb_proj' < 90, strofreal(round(`wdb_proj')) + " s", strofreal(round(`wdb_proj'/60)) + " min")
      * the projection gets a line of its own, indented by two, and the marks resume below it
      dis as text _newline " " _continue
      dis as text " (~`wdb_ptxt' projected for `reps' replicates`=cond("`jkacc'" != "", " + `wdb_C' jackknife fits", "")')" _continue
      dis as text _newline "  " _continue
    }
    if "`mode'" == "bayes" {
      frame `mbfr': qui replace __wdbdraw = el("`wdbdrawm'", __wdbrow, `r')
      if `wdb_dow' frame `mbfr': mata: wooldid_bootwrow("`wmat'", `r', "__wdbdraw")
    }
    else if "`reid'" == "" {
      * standard count path: cluster multiplicities from bsample on a copy of the map frame
      * (map-frame draws equal full-data draws under the cluster()+idcluster() form; plain bsample
      * diverges)
      cap frame drop `wdbcf'
      frame copy `mbfr' `wdbcf'
      frame `wdbcf' {
        bsample, cluster(`clusv') idcluster(__wdbns)
        qui gegen double __wdbcnt = count(__wdbns), by(`clusv')
        qui bysort `clusv': keep if _n == 1
      }
      frame `mbfr' {
        cap drop __wdblnk
        cap drop __wdbcnt
        qui frlink m:1 `clusv', frame(`wdbcf') generate(__wdblnk)
        qui frget __wdbcnt = __wdbcnt, from(__wdblnk)
        qui replace __wdbdraw = cond(missing(__wdbcnt), 0, __wdbcnt)
        qui drop __wdbcnt __wdblnk
        if `wdb_dow' mata: wooldid_bootwrow("`wmat'", `r', "__wdbdraw")
      }
      frame drop `wdbcf'
    }
    else {
      * physical re-id leg (cell-weighted estimands): resample the full estimation universe and
      * re-identify duplicated clusters' units so a twice-drawn cluster contributes its cells
      * twice - the textbook cluster bootstrap of the equal-cell-weighted estimands. same-seed
      * draws equal the count path's (one bsample per rep, same form).
      * The unit rule is two-regime, on `wdb_nest' decided above. Under nesting, group(drawid, i)
      * assigns each drawn copy fresh unit codes, which is what makes a twice-drawn cluster's cells
      * count twice in the equal-cell weighting. Under a finer or cross-cutting cluster the same
      * rule is wrong and silently so: a unit straddling two clusters would be split into two units
      * in every replication whether or not anything was duplicated, and the unit fixed effects
      * would become per-(cluster, unit) effects. There the rule is to keep i and let a twice-drawn
      * sub-unit cluster arrive as duplicate rows inside its unit's cell - which the estimator
      * already carries, since a cell holds many rows whenever i is a cohort and the collapse
      * replaces it with the cell's estimand-weighted mean (the duplicates are more rows carrying
      * more weight).
      * The regimes are not interchangeable in the other direction either: keeping i under nesting
      * would make a twice-drawn cluster's cells identical duplicates that the equal-cell weighting
      * counts once, collapsing the composition variance of att_i toward zero. With no cluster() at
      * all the resampling unit is the observation, so the draw is a plain bsample and there is no
      * drawn-cluster identity to re-identify by (nor any __wdbns to build one from)
      cap frame drop `wdbrf'
      qui frame
      frame copy `r(currentframe)' `wdbrf'
      frame `wdbrf' {
        qui keep if `smp'
        if "`clus'" == "" bsample
        else bsample, cluster(`clusv') idcluster(__wdbns)
        if `wdb_dow' mata: wooldid_bootwrowx("`wmat'", `r', "`clusv'", "__wdbns")
        if `wdb_nest' qui gegen double __wdbnewi = group(__wdbns `i')
        else qui gen double __wdbnewi = `i'
        * under nesting the covariate payloads that name i arrive with the fresh unit code in
        * their place (repopts2, built by the shell; the comment there says why and what it
        * cannot reach). WOOLDID_BOOTNOCOVSUB is an internal diagnostic global:
        * set, it withholds that rewrite so the same seed
        * can be run with the covariates pooled across copies, the negative control the
        * gates suite uses. Not a user option; nothing in wooldid sets it
        if `wdb_nest' & `"`repopts2'"' != "" & "${WOOLDID_BOOTNOCOVSUB}" == "" local wdb_ropts `repopts2'
        else local wdb_ropts `repopts'
        nobreak {
          global WOOLDID_REPMODE 1
          if `wdb_refskip' global WOOLDID_REFSKIP 1
        cap qui wooldid `y' __wdbnewi `t' `ttrevar' `wtif0' , `wdb_ropts'
          local wdrepdone = _rc
          global WOOLDID_REPMODE
          global WOOLDID_REFSKIP
        }
        cap error `wdrepdone'
        local wdb_rrc = _rc
      }
      if `wdb_rrc' == 1 {
        cap frame drop `wdbrf'
        dis as result " "
        error 1
      }
      local badrep = `wdb_rrc' != 0
      if `badrep' == 0 {
        * the replicate rule: a replication counts only if it estimated every coefficient the
        * observed run did (wooldid_bootgrab, against `qmask'). One that lacks any fails whole:
        * its row is missing in the accumulator, no cell is
        * harvested from it, and it is counted in `nfail' with the replications that did not run
        local wdb_qfail 0
        mata: wooldid_bootgrab("`accname'", `r', "`obsb'", "", "`qmask'")
        if `wdb_qfail' == 0 {
          if "`cellacc'" != "" mata: wooldid_bootcells("`cellacc'", `r', `wdb_ncfx', 0, "`wdbrf'", "`i'")
        }
        else local badrep 1
      }
      if `badrep' == 0 local ++ndone
      else local ++nfail
      cap frame drop `wdbrf'
      if `badrep' dis as error "x" _continue
      else dis as text "." _continue
      if mod(`r', 50) == 0 dis as text " " `r' _newline "  " _continue
      local wdb_eol = mod(`r', 50) == 0
      if `badrep' wooldid_bootmon , nfail(`nfail') reps(`reps') rep(`r') mon(`wdb_mon') si(`si')
      continue
    }
    cap drop `drawv'
    qui frget `drawv' = __wdbdraw, from(`lnk')
    cap drop `repw'
    qui gen double `repw' = `basew' * `drawv'
    * WOOLDID_REPLATW names the multiplicity alone, for latticeignoreweights: its lattice drops
    * the base weight but must keep the multiplicity, or every replication would bin the
    * distinct drawn rows (bayes: the original sample) instead of the resample the re-id leg
    * bins. read once by the worker and cleared here with the marker. not set for the
    * jackknife below, whose 0/1 draws already reach the lattice through the markout
    nobreak {
      global WOOLDID_REPMODE 1
      global WOOLDID_REPLATW `drawv'
      if `wdb_refskip' global WOOLDID_REFSKIP 1
    cap qui wooldid `repcall' [`wtype2'=`repw'] , `repopts'
      local wdrepdone = _rc
      global WOOLDID_REPMODE
      global WOOLDID_REPLATW
      global WOOLDID_REFSKIP
    }
    * bayes keeps every cluster in every replication at a positive weight, and the screens are
    * unweighted, so every replication meets them on the rows of the first: once that one has
    * run them and passed (rc 0), the rest may skip them
    if "`mode'" == "bayes" & `r' == 1 & `wdrepdone' == 0 & `wdb_dpos' == 1 local wdb_refskip 1
    cap error `wdrepdone'
    if _rc == 1 {
      dis as result " "
      error 1
    }
    local badrep = _rc != 0
    if `badrep' == 0 {
      * the replicate rule: a replication counts only if it estimated every coefficient the
      * observed run did (wooldid_bootgrab, against `qmask'). One that lacks any fails whole:
      * its row is missing in the accumulator, no cell is
      * harvested from it, and it is counted in `nfail' with the replications that did not run
      local wdb_qfail 0
      mata: wooldid_bootgrab("`accname'", `r', "`obsb'", "", "`qmask'")
      if `wdb_qfail' == 0 {
        if "`cellacc'" != "" mata: wooldid_bootcells("`cellacc'", `r', `wdb_ncfx', 0)
      }
      else local badrep 1
    }
    if `badrep' == 0 local ++ndone
    else local ++nfail
    * one mark per replication (a failed replication prints an x), with the count after
    * every 50 marks
    if `badrep' dis as error "x" _continue
    else dis as text "." _continue
    if mod(`r', 50) == 0 dis as text " " `r' _newline "  " _continue
    * 1 when the row has just ended (a count, or the monitor's caution: wooldid_bootmon sets it
    * too), so 'done' takes no space of its own
    local wdb_eol = mod(`r', 50) == 0
    if `badrep' wooldid_bootmon , nfail(`nfail') reps(`reps') rep(`r') mon(`wdb_mon') si(`si')
  }
  dis as text cond(`wdb_eol', "done", " done")
  * the BCa acceleration needs a delete-one-cluster jackknife - G extra fast fits, each dropping
  * one cluster by a zero weight through the same map-frame link the count leg uses (a zero
  * weight excludes the observation under every weight type). Rows of jkacc = clusters in
  * map-frame order; a fit that fails leaves its row missing (the acceleration then uses the
  * clusters that fitted, with a caution downstream). Only under bootcitype(bca)
  if "`jkacc'" != "" {
    matrix `jkacc' = J(`wdb_C', `wdb_K', .)
    matrix colnames `jkacc' = `wdbnames0'
    * the label on a line of its own, then the marks in rows of 50, each followed by the count,
    * as the replications' rows
    dis as text "Jackknife for the BCa acceleration (`wdb_C' clusters):"
    dis as text "  " _continue
    forval g = 1/`wdb_C' {
      frame `mbfr': qui replace __wdbdraw = (__wdbrow != `g')
      cap drop `drawv'
      qui frget `drawv' = __wdbdraw, from(`lnk')
      cap drop `repw'
      qui gen double `repw' = `basew' * `drawv'
      nobreak {
        global WOOLDID_REPMODE 1
        if `wdb_refok' global WOOLDID_REFSKIP 1
      cap qui wooldid `repcall' [`wtype2'=`repw'] , `repopts'
        local wdrepdone = _rc
        global WOOLDID_REPMODE
        global WOOLDID_REFSKIP
      }
      cap error `wdrepdone'
      if _rc == 1 {
        dis as result " "
        error 1
      }
      if _rc == 0 mata: wooldid_bootgrab("`jkacc'", `g', "`obsb'")
      if `wdrepdone' != 0 dis as error "x" _continue
      else dis as text "." _continue
      if mod(`g', 50) == 0 dis as text " " `g' _newline "  " _continue
    }
    dis as text cond(mod(`wdb_C', 50) == 0, "done", " done")
  }
  cap drop `lnk'
  cap drop `drawv'
  cap drop `repw'
  frame drop `mbfr'

  if `ndone' == 0 {
    dis as error "{p 0 4 2}Error: none of the `reps' bootstrap replicates estimated successfully.{p_end}"
    exit 459
  }

  c_local wdb_r_done `ndone'
  c_local wdb_r_fail `nfail'
  * the resampling-unit count: clusters, or observations under the observation-level
  * branch. bootdf(clusters) turns this into the t degrees of freedom
  c_local wdb_r_nclus `wdb_C'
  c_local wdb_r_rng0 `wdb_rng0'
end

* the replication-failure monitor, called by wooldid_bootrun after each failed replication.
* The moment failed replications reach 20% of reps(), the run stops under default safety if
* 20% or more of reps() are still to run, and otherwise - under safety(off), or with fewer than
* 20% left - cautions once and carries on (the footer's failed-replicate count still prints,
* from e(boot_failed)). rep() is the
* index of the replication that just failed, so reps - rep are still to run. si() is the user's
* own safety() value. 5*nfail >= reps and 5*(reps - rep) >= reps are the integer forms of
* nfail/reps >= .2 and (reps - rep)/reps >= .2, so a round reps() has no floating-point edge.
* mon() is the caller's once-only flag, set back through c_local. A separate program rather
* than two inline copies in wooldid_bootrun
cap prog drop wooldid_bootmon
prog def wooldid_bootmon
version 16.0
  syntax , nfail(integer) reps(integer) rep(integer) mon(integer) [si(string)]
  if `mon' == 1 | 5*`nfail' < `reps' exit
  c_local wdb_mon 1
  * the caution ends the row, and the next one opens with its indent
  c_local wdb_eol 1
  * the dots line is open (_continue): close it before printing
  dis as text ""
  if "`si'" != "off" & 5*(`reps' - `rep') >= `reps' {
    dis as error "{p 0 4 2}Error: 20% of bootstrap replicates have failed to estimate. To proceed anyway, set safety(off).{p_end}"
    exit 459
  }
  dis as text "{p 0 4 2}Caution: 20% of bootstrap replicates have failed to estimate.{p_end}"
  dis as text "  " _continue
end

cap prog drop wooldid_bootwire
prog def wooldid_bootwire, eclass
version 16.0
*** bootstrap rewiring: replaces the reported inference surfaces with the bootstrap covariance.
*** Point estimates never change. Surfaces rewired here: e(wdidmainresults) +
*** e(wdidsgresults_*) se/z/p/ci columns, e(V) (listwise complete-case bootstrap covariance;
*** analytic V preserved hidden as e(V_analytic)), e(V_es_*) (name-aligned listwise subblocks;
*** analytic kept hidden as e(V_es_analytic_*); posted with no twin for a family the analytic
*** run withheld under cell containment), the VCE header text, and the e(boot_*)
*** metadata. The pwsgs/prepwsgs inference columns and the allsgssame scalars are not rewired
*** here: under bootstrap wooldid_bootjnt owns those cells.
  syntax , [mode(string) reps(integer 0) acc(string) obsb(string) done(string) fail(string) level(real 0) clus(varlist) rseed(string) bootdf(string) bdisp(string) nclus(integer 0) jkacc(string) sb(string)]
  if `level' == 0 local level = c(level)
  * reference distribution for the reported statistics (bootdf()): missing = normal
  local wdbdf = .
  if "`bootdf'" != "" & "`bootdf'" != "normal" {
    if "`bootdf'" == "clusters" local wdbdf = `nclus' - 1
    else local wdbdf = `bootdf'
    if `wdbdf' < 1 {
      wooldid_lead dis as text "{p 0 4 2}Caution: bootdf(`bootdf') resolves to `wdbdf' degrees of freedom; falling back to normal critical values.{p_end}"
      local wdbdf = .
    }
  }
  local wdblab = cond(`wdbdf' < ., "t", "z")

  * -------- column-position walk: e(b) col k <-> results-matrix row (positional:
  * e(b) is built by stacking wdidpooled + the SG blocks in sglist order, so the
  * correspondence is structural). excluded columns = rows whose reported
  * ESTIMATE is missing (amevoid and friends re-enter e(b) as structural zeros, so
  * e(b) itself is never missing - the results matrices carry the truth)
  tempname wm excl
  matrix `wm' = e(wdidmainresults)
  local nmain = rowsof(`wm')
  local K = colsof(`obsb')
  matrix `excl' = J(1, `K', 0)
  local sgl `e(wdid_sglist)'
  * THE e(b) COLUMN CURSOR. e(b) is built by stacking wdidpooled then the subgroup blocks
  * in e(wdid_sglist) order, so column k of e(b) is row k of the concatenated results
  * matrices. `kk' walks that concatenation and is deliberately NOT reset at the subgroup
  * boundary. Three separate main-table walks in this program each restart it and run to
  * `nmain', and the subgroup loop then continues from whichever ran last - only THIS
  * first walk is validated (the `kk' != `K'' check below). The later walks, and the
  * `kk0`sg''/`kkP'/`kkE' re-walks inside the subgroup loop, are unguarded: a new walk
  * that resets `kk' and does not end at exactly `nmain', or a stray `local kk 0' between
  * the last main-table walk and the subgroup loop, shifts every subgroup standard error
  * one column with no error and no caution - the coefficients stay right and the
  * inference belongs to the neighbouring estimate
  local kk 0
  forval rr = 1/`nmain' {
    local ++kk
    if `wm'[`rr', 1] >= . matrix `excl'[1, `kk'] = 1
  }
  foreach sg of local sgl {
    tempname wsg`sg'
    cap matrix `wsg`sg'' = e(wdidsgresults_`sg')
    if _rc == 0 {
      forval rr = 1/`=rowsof(`wsg`sg'')' {
        local ++kk
        if `wsg`sg''[`rr', 1] >= . matrix `excl'[1, `kk'] = 1
      }
    }
  }
  if `kk' != `K' {
    * structural mismatch between the stacked results matrices and e(b) - should be
    * impossible (every run with subgroups() posts one table per realized subgroup); fail loudly
    * rather than rewire misaligned inference
    dis as error "{p 0 4 2}Error: something about your given data/specification has uncovered a novel wooldid bug; please report it with information about your situation and the following text: bootstrap rewiring found `kk' results-matrix rows against `K' coefficient columns; the inference surfaces cannot be aligned.{p_end}"
    exit 459
  }

  * -------- moments (mata): per-column se over available reps (R-1, dev from rep mean);
  * listwise complete-case covariance over non-excluded columns (PSD by construction;
  * pairwise-complete can be indefinite); sentinel -1e100 diagonal + zeroed
  * off-diagonals for excluded / <2-available columns
  tempname bse bmean bV bcnt
  * every completed replication carries every non-excluded column (a replication that lost
  * one failed whole in wooldid_bootrun), so the per-column pass behind se[k] and the listwise
  * pass behind V run on the same rows on every non-excluded column, and e(boot_N_V) and
  * e(boot_navail) both equal the completed count there. wooldid_bootfin still rescales each
  * identified diagonal of V to the per-column se, which keeps sqrt(diag(e(V_boot))) bit-equal
  * to the printed se column, so a hand-run test or lincom on e(V) reproduces the
  * bootcitype(wald) numbers. A column the listwise pass found no variance for carries the
  * -1e100 sentinel in e(V).
  * SIDE CHANNEL: this helper also returns through st_local, setting `wdb_nlw' (the
  * listwise row count posted as e(boot_N_V)). Several other Mata helpers in this program do
  * the same (wdb_vesok, wdb_gblank), which is why locals appear
  * below with no assignment anywhere in the ado. A helper that returns early without setting
  * its local leaves the ado reading an empty macro: `ereturn scalar boot_N_V = ' is r(198),
  * and `if "`wdb_vesok'" == "1"' silently takes the failure branch
  mata: wooldid_bootfin("`acc'", "`excl'", "`bse'", "`bmean'", "`bV'", "`bcnt'")

  * -------- the critical value for the reported level, computed before the rewiring loop
  * below because that loop builds the normal-family endpoints b +/- zc*se from it, and the
  * cell-level wiring is handed it too. It depends only on `wdbdf', fixed above, and `level'
  local zc = cond(`wdbdf' < ., invt(`wdbdf', 1 - (100 - `level')/200), invnormal(1 - (100 - `level')/200))

  * -------- CI flavors: normal / percentile / bias-corrected at level(), the classic percentile
  * p dual to the percentile interval, and the BC median-bias z0 (the share of draws below the
  * observed estimate, a draw tied with it counting half: wooldid_bootz0).
  * This call has to run here rather than in wooldid_bootjnt: the rewiring loop below reads
  * `cip'/`cipp' to build the percentile package, and bootjnt runs after this program and
  * cannot see `excl', which the blanking rule needs
  tempname cin cip cib cipp cbp cz0
  mata: wooldid_bootci("`acc'", "`obsb'", `level', "`cin'", "`cip'", "`cib'", "`cipp'", "`cbp'", "`cz0'", `wdbdf')
  * the BCa family (only under bootcitype(bca), when the jackknife ran): the acceleration
  * a_k from the delete-one-cluster jackknife, z0 as the BC family's, the endpoints at the
  * BCa-adjusted levels by the same order-statistic rule, and the p that inverts them at
  * the null
  local wdbbca = ("`jkacc'" != "")
  if `wdbbca' {
    cap confirm matrix `jkacc'
    if _rc != 0 local wdbbca 0
  }
  tempname ciba cbap cacc
  if `wdbbca' mata: wooldid_bootbca("`acc'", "`obsb'", "`jkacc'", `level', "`ciba'", "`cbap'", "`cacc'")
  else {
    matrix `ciba' = J(2, colsof(`obsb'), .)
    matrix `cbap' = J(1, colsof(`obsb'), .)
    matrix `cacc' = J(1, colsof(`obsb'), .)
  }

  * -------- rewire the results matrices: cols 2-6 = se t/z p lb ub at level()
  * (`zc' is computed above, before the CI flavors, which consume it)
  local kk 0
  forval rr = 1/`nmain' {
    local ++kk
    if `excl'[1, `kk'] == 0 & `bse'[1, `kk'] < . & `bse'[1, `kk'] > 0 {
      matrix `wm'[`rr', 2] = `bse'[1, `kk']
      matrix `wm'[`rr', 3] = `wm'[`rr', 1]/`bse'[1, `kk']
      matrix `wm'[`rr', 4] = cond(`wdbdf' < ., 2*ttail(`wdbdf', abs(`wm'[`rr', 3])), 2*normal(-abs(`wm'[`rr', 3])))
      matrix `wm'[`rr', 5] = `wm'[`rr', 1] - `zc'*`bse'[1, `kk']
      matrix `wm'[`rr', 6] = `wm'[`rr', 1] + `zc'*`bse'[1, `kk']
    }
    else {
      forval cc = 2/6 {
        matrix `wm'[`rr', `cc'] = .
      }
    }
  }
  * column labels: the test statistic is z-based at level() (bootstrap convention). the
  * interval columns already carry the level: the worker names them lb<level>/ub<level>
  local wmc : colnames `wm'
  local wmc : subinstr local wmc "t" "`wdblab'", word
  local wmc : subinstr local wmc "z" "`wdblab'", word
  matrix colnames `wm' = `wmc'

  * -------- every inference family, always: every flavour is computed and stored in e() on
  * every bootstrap run, and bootcitype() chooses only which one the printed table carries.
  * The sd family is what the loop above just wrote; the percentile family is built here from
  * the percentile interval and its dual p (bc and bca likewise from theirs), so b +/- zc*se does not reproduce that interval
  * when it is asymmetric - the interval is the primary object. The statistic column keeps its
  * z/t label; its tail probability is not the reported p, which is a count, and the help
  * says so
  local bdisp = cond("`bdisp'" == "", "percentile", "`bdisp'")
  tempname wmsd wmpct wmbc wmbca
  local wdbbcamiss 0
  matrix `wmsd' = `wm'
  matrix `wmpct' = `wm'
  matrix `wmbc' = `wm'
  matrix `wmbca' = `wm'
  * the standard error column is the bootstrap standard deviation in every
  * display, percentile and bias-corrected included - the convention the literature and Stata's
  * own bootstrap prefix follow. So b +/- c*se does not reproduce a percentile or BC interval,
  * which is the ordinary, expected reading of a bootstrap table rather than a wooldid
  * peculiarity.
  * The endpoints are copied by matrix reference, never through a local: `local x =
  * matrix[i,j]' round-trips the double through a decimal string, which loses the last bits and
  * would leave the displayed interval merely close to e(boot_ci_percentile) rather than
  * identical to it
  local kk 0
  forval rr = 1/`nmain' {
    local ++kk
    if `excl'[1, `kk'] == 0 & `bse'[1, `kk'] < . & `bse'[1, `kk'] > 0 & `cip'[1, `kk'] < . & `cip'[2, `kk'] < . {
      matrix `wmpct'[`rr', 2] = `bse'[1, `kk']
      matrix `wmpct'[`rr', 3] = `wmpct'[`rr', 1]/`bse'[1, `kk']
      matrix `wmpct'[`rr', 4] = `cipp'[1, `kk']
      matrix `wmpct'[`rr', 5] = `cip'[1, `kk']
      matrix `wmpct'[`rr', 6] = `cip'[2, `kk']
    }
    else {
      forval cc = 2/6 {
        matrix `wmpct'[`rr', `cc'] = .
      }
    }
    if `excl'[1, `kk'] == 0 & `bse'[1, `kk'] < . & `bse'[1, `kk'] > 0 & `cib'[1, `kk'] < . & `cib'[2, `kk'] < . {
      matrix `wmbc'[`rr', 2] = `bse'[1, `kk']
      matrix `wmbc'[`rr', 3] = `wmbc'[`rr', 1]/`bse'[1, `kk']
      matrix `wmbc'[`rr', 4] = `cbp'[1, `kk']
      matrix `wmbc'[`rr', 5] = `cib'[1, `kk']
      matrix `wmbc'[`rr', 6] = `cib'[2, `kk']
    }
    else {
      forval cc = 2/6 {
        matrix `wmbc'[`rr', `cc'] = .
      }
    }
    if `excl'[1, `kk'] == 0 & `bse'[1, `kk'] < . & `bse'[1, `kk'] > 0 {
      matrix `wmbca'[`rr', 2] = `bse'[1, `kk']
      matrix `wmbca'[`rr', 3] = `wmbca'[`rr', 1]/`bse'[1, `kk']
      * an unavailable BCa family (no acceleration, or an adjusted endpoint level
      * outside (0,1)) blanks the p-value and interval only; the bootstrap SD stands
      if `ciba'[1, `kk'] < . & `ciba'[2, `kk'] < . {
        matrix `wmbca'[`rr', 4] = `cbap'[1, `kk']
        matrix `wmbca'[`rr', 5] = `ciba'[1, `kk']
        matrix `wmbca'[`rr', 6] = `ciba'[2, `kk']
      }
      else {
        forval cc = 4/6 {
          matrix `wmbca'[`rr', `cc'] = .
        }
        local ++wdbbcamiss
      }
    }
    else {
      forval cc = 2/6 {
        matrix `wmbca'[`rr', `cc'] = .
      }
    }
  }
  * NB: `ereturn matrix' MOVES its source (the tempname is dropped), so the selected
  * family must be copied into `wm' before the two posts, not after. Every family and twin
  * carries the column names set on `wm' above
  if "`bdisp'" == "percentile" matrix `wm' = `wmpct'
  else if "`bdisp'" == "bc"       matrix `wm' = `wmbc'
  else if "`bdisp'" == "bca"      matrix `wm' = `wmbca'
  ereturn hidden matrix boot_wald_mainresults = `wmsd'
  * every other display family's table name derives from e(boot_citype) - bc, bca, wald - but
  * the default posts "percentile" against boot_pctl_mainresults, so the derivation would fail
  * on exactly the case a user hits first. post the derivable name as an alias: pure addition,
  * and the short name still works.
  * nb the `, copy' - see the note above: `ereturn matrix' moves its source, so the first of
  * the two posts has to copy or the second finds no matrix (r(111) on every bootstrap)
  ereturn hidden matrix boot_pctl_mainresults = `wmpct', copy
  ereturn hidden matrix boot_percentile_mainresults = `wmpct'
  ereturn hidden matrix boot_bc_mainresults = `wmbc'
  if `wdbbca' ereturn hidden matrix boot_bca_mainresults = `wmbca'

  * the displayed family's p-value and interval by e(b) column, posted below as e(p), e(ci_l)
  * and e(ci_u) for esttab. They are read from the final table,
  * the one printed, so under every bootcitype()
  * they are the printed numbers, blank where the table is blank. Main-table row rr is e(b)
  * column rr; the subgroup rows follow from kk0`sg' below. Copied by matrix reference, never
  * through a local, which would round the doubles
  tempname wdbep wdbel wdbeu
  matrix `wdbep' = J(1, `K', .)
  matrix `wdbel' = J(1, `K', .)
  matrix `wdbeu' = J(1, `K', .)
  forval rr = 1/`nmain' {
    matrix `wdbep'[1, `rr'] = `wm'[`rr', 4]
    matrix `wdbel'[1, `rr'] = `wm'[`rr', 5]
    matrix `wdbeu'[1, `rr'] = `wm'[`rr', 6]
  }
  ereturn matrix wdidmainresults = `wm'
  foreach sg of local sgl {
    cap confirm matrix `wsg`sg''
    if _rc != 0 continue
    local kk0`sg' = `kk'
    forval rr = 1/`=rowsof(`wsg`sg'')' {
      local ++kk
      if `excl'[1, `kk'] == 0 & `bse'[1, `kk'] < . & `bse'[1, `kk'] > 0 {
        matrix `wsg`sg''[`rr', 2] = `bse'[1, `kk']
        matrix `wsg`sg''[`rr', 3] = `wsg`sg''[`rr', 1]/`bse'[1, `kk']
        matrix `wsg`sg''[`rr', 4] = cond(`wdbdf' < ., 2*ttail(`wdbdf', abs(`wsg`sg''[`rr', 3])), 2*normal(-abs(`wsg`sg''[`rr', 3])))
        matrix `wsg`sg''[`rr', 5] = `wsg`sg''[`rr', 1] - `zc'*`bse'[1, `kk']
        matrix `wsg`sg''[`rr', 6] = `wsg`sg''[`rr', 1] + `zc'*`bse'[1, `kk']
      }
      else {
        forval cc = 2/6 {
          matrix `wsg`sg''[`rr', `cc'] = .
        }
      }
    }
    local wsc : colnames `wsg`sg''
    local wsc : subinstr local wsc "t" "`wdblab'", word
    local wsc : subinstr local wsc "z" "`wdblab'", word
    matrix colnames `wsg`sg'' = `wsc'

    * every family for the subgroup coefficient rows too, same rule as the main table
    * above (and the same `ereturn matrix' move-not-copy caveat: select into the live
    * matrix BEFORE posting the twins)
    tempname wssd`sg' wspct`sg' wsbc`sg' wsbca`sg'
    matrix `wssd`sg'' = `wsg`sg''
    matrix `wspct`sg'' = `wsg`sg''
    matrix `wsbc`sg'' = `wsg`sg''
    matrix `wsbca`sg'' = `wsg`sg''
    local kkP = `kk0`sg''
    forval rr = 1/`=rowsof(`wsg`sg'')' {
      local ++kkP
      if `excl'[1, `kkP'] == 0 & `bse'[1, `kkP'] < . & `bse'[1, `kkP'] > 0 & `cip'[1, `kkP'] < . & `cip'[2, `kkP'] < . {
        matrix `wspct`sg''[`rr', 2] = `bse'[1, `kkP']
        matrix `wspct`sg''[`rr', 3] = `wspct`sg''[`rr', 1]/`bse'[1, `kkP']
        matrix `wspct`sg''[`rr', 4] = `cipp'[1, `kkP']
        matrix `wspct`sg''[`rr', 5] = `cip'[1, `kkP']
        matrix `wspct`sg''[`rr', 6] = `cip'[2, `kkP']
      }
      else {
        forval cc = 2/6 {
          matrix `wspct`sg''[`rr', `cc'] = .
        }
      }
      if `excl'[1, `kkP'] == 0 & `bse'[1, `kkP'] < . & `bse'[1, `kkP'] > 0 & `cib'[1, `kkP'] < . & `cib'[2, `kkP'] < . {
        matrix `wsbc`sg''[`rr', 2] = `bse'[1, `kkP']
        matrix `wsbc`sg''[`rr', 3] = `wsbc`sg''[`rr', 1]/`bse'[1, `kkP']
        matrix `wsbc`sg''[`rr', 4] = `cbp'[1, `kkP']
        matrix `wsbc`sg''[`rr', 5] = `cib'[1, `kkP']
        matrix `wsbc`sg''[`rr', 6] = `cib'[2, `kkP']
      }
      else {
        forval cc = 2/6 {
          matrix `wsbc`sg''[`rr', `cc'] = .
        }
      }
      if `excl'[1, `kkP'] == 0 & `bse'[1, `kkP'] < . & `bse'[1, `kkP'] > 0 {
        matrix `wsbca`sg''[`rr', 2] = `bse'[1, `kkP']
        matrix `wsbca`sg''[`rr', 3] = `wsbca`sg''[`rr', 1]/`bse'[1, `kkP']
        * an unavailable BCa family (no acceleration, or an adjusted endpoint level outside
        * (0,1)) blanks the p-value and interval only; the bootstrap SD stands
        if `ciba'[1, `kkP'] < . & `ciba'[2, `kkP'] < . {
          matrix `wsbca`sg''[`rr', 4] = `cbap'[1, `kkP']
          matrix `wsbca`sg''[`rr', 5] = `ciba'[1, `kkP']
          matrix `wsbca`sg''[`rr', 6] = `ciba'[2, `kkP']
        }
        else {
          forval cc = 4/6 {
            matrix `wsbca`sg''[`rr', `cc'] = .
          }
          local ++wdbbcamiss
        }
      }
      else {
        forval cc = 2/6 {
          matrix `wsbca`sg''[`rr', `cc'] = .
        }
      }
    }
    if "`bdisp'" == "percentile"    matrix `wsg`sg'' = `wspct`sg''
    else if "`bdisp'" == "bc"       matrix `wsg`sg'' = `wsbc`sg''
    else if "`bdisp'" == "bca"      matrix `wsg`sg'' = `wsbca`sg''
    * the hidden twins are skipped when a name would exceed 32 characters (a 13+ digit
    * subgroup value); the visible table is unaffected
    if strlen("boot_pctl_sgresults_`sg'") <= 32 {
      ereturn hidden matrix boot_wald_sgresults_`sg' = `wssd`sg''
      ereturn hidden matrix boot_pctl_sgresults_`sg' = `wspct`sg''
      ereturn hidden matrix boot_bc_sgresults_`sg' = `wsbc`sg''
      if `wdbbca' ereturn hidden matrix boot_bca_sgresults_`sg' = `wsbca`sg''
    }
    local kkE = `kk0`sg''
    forval rr = 1/`=rowsof(`wsg`sg'')' {
      local ++kkE
      matrix `wdbep'[1, `kkE'] = `wsg`sg''[`rr', 4]
      matrix `wdbel'[1, `kkE'] = `wsg`sg''[`rr', 5]
      matrix `wdbeu'[1, `kkE'] = `wsg`sg''[`rr', 6]
    }
    ereturn matrix wdidsgresults_`sg' = `wsg`sg''
  }

  * -------- e(V): preserve the analytic V hidden, repost the bootstrap covariance
  tempname vold vnew
  * guard: reading an absent e(V) via cap matrix yields a fabricated 1x1 missing
  * scalar - confirm the matrix exists before preserving it
  cap confirm matrix e(V)
  local wdb_hadv = _rc == 0
  if `wdb_hadv' {
    matrix `vold' = e(V)
    ereturn hidden matrix V_analytic = `vold'
  }
  matrix `vnew' = `bV'
  local obn : colfullnames `obsb'
  matrix rownames `vnew' = `obn'
  matrix colnames `vnew' = `obn'
  * repost, not post, on purpose: `ereturn repost V=' does not re-run `ereturn post''s
  * positive-definiteness screen (a 2x2 with V[1,1] = -1e100 reposts rc 0 and comes back
  * verbatim), and the -1e100 sentinel rows wooldid_bootfin manufactures for excluded or
  * under-available columns would otherwise trip it - so an unidentified variance prints as
  * missing rather than as a fabricated 0. The cost is that e(V) can leave this program
  * indefinite, so any downstream consumer that inverts it or takes the square root of its
  * diagonal (test, lincom, honestdid, the pretrendtest path) must screen for a
  * non-positive-finite diagonal first
  cap ereturn repost V = `vnew'
  local wdb_vposted = _rc == 0
  * NOT redundant: `ereturn repost V = `vnew'' MOVES its source exactly as `ereturn matrix
  * name = mat' does - `confirm matrix' on the source gives rc 0 before and r(111) after -
  * so `vnew' no longer exists here and has to be rebuilt from `bV' (the retained master
  * copy, kept for precisely this reason) with its stripes re-applied before e(V_boot) can
  * be posted. Delete these three lines and every bootstrap run dies r(111) on the ereturn
  * below
  cap matrix `vnew' = `bV'
  matrix rownames `vnew' = `obn'
  matrix colnames `vnew' = `obn'
  ereturn matrix V_boot = `vnew'
  * e(caution_V) describes the e(V) actually posted. The worker wrote it for the analytic
  * matrix; once the bootstrap covariance replaces it, count the -1e100 diagonals
  * wooldid_bootfin writes and re-post or clear it. On a failed repost e(V) is still the
  * analytic matrix and the worker's local still describes it
  if `wdb_vposted' {
    mata: st_local("wdb_vph", strofreal(sum(diagonal(st_matrix("e(V)")) :< 0)))
    if `wdb_vph' > 0 ereturn local caution_V "e(V) contains placeholder values for the `wdb_vph' of `=colsof(e(V))' estimates for which standard errors could not be estimated."
    else ereturn local caution_V
  }

  * -------- e(V_es_*): name-aligned listwise subblocks replace the analytic event-study
  * surface (honestdid entry point); analytic kept hidden. b_es is untouched (point
  * estimates). subblock columns are matched by relyr-anchored e(b) names.
  * A family the observed run withheld under cell containment (the worker lists those in
  * e(wdid_vesheld)) has no analytic matrix; it gets
  * the replication covariance all the same, on the horizon names of its e(b_es_*), and no
  * analytic twin
  local wdbf2 att att_it ame ame_it
  foreach sg of local sgl {
    local wdbf2 `wdbf2' att_s`sg' att_it_s`sg' ame_s`sg' ame_it_s`sg'
  }
  local wdbheld `e(wdid_vesheld)'
  foreach fk of local wdbf2 {
    tempname evold evnew
    local wdbvdraw 0
    cap confirm matrix e(V_es_`fk')
    if _rc != 0 {
      local wdbinheld : list fk in wdbheld
      if !`wdbinheld' continue
      cap confirm matrix e(b_es_`fk')
      if _rc != 0 continue
      * a zero template carrying the horizon names in both stripes, the names wooldid_bootves
      * maps to e(b) columns; the worker stripes b_es and V_es from the same list
      matrix `evold' = e(b_es_`fk')
      local wdbvn : colnames `evold'
      matrix `evold' = J(colsof(`evold'), colsof(`evold'), 0)
      matrix rownames `evold' = `wdbvn'
      matrix colnames `evold' = `wdbvn'
      local wdbvdraw 1
    }
    else matrix `evold' = e(V_es_`fk')
    mata: wooldid_bootves("`acc'", "`excl'", "`fk'", "`evold'", "`evnew'")
    if "`wdb_vesok'" == "1" {
      if !`wdbvdraw' ereturn hidden matrix V_es_analytic_`fk' = `evold'
      ereturn matrix V_es_`fk' = `evnew'
      * e(caution_V_es_`fk') and e(es_ndegen_`fk') describe the bootstrap matrix now posted,
      * counted by the worker's rule: a diagonal that is not positive and finite
      mata: st_local("wdb_vesnb", strofreal(sum(!((diagonal(st_matrix("e(V_es_`fk')")) :> 0) :& (diagonal(st_matrix("e(V_es_`fk')")) :< .)))))
      if `wdb_vesnb' > 0 {
        cap ereturn local caution_V_es_`fk' "e(V_es_`fk') contains placeholder and invalid values for `wdb_vesnb' of `=colsof(e(V_es_`fk'))' horizons."
        cap ereturn scalar es_ndegen_`fk' = `wdb_vesnb'
      }
      else {
        cap ereturn local caution_V_es_`fk'
        cap mata: st_numscalar("e(es_ndegen_`fk')", J(0,0,.))
      }
    }
    else if !`wdbvdraw' {
      * the swap failed, so e(V_es_`fk') keeps its analytic value. pretrendtest() consumes this
      * matrix, so a silent fallback would feed Roth's formula an analytic covariance under a
      * bootstrap header. record it: wooldid_ptp skips every family named in
      * e(boot_ves_failed), and every family with no e(V_es_*) at all. A withheld family whose
      * replication covariance could not be formed simply stays withheld, and is not named here
      local wdb_vesbad `wdb_vesbad' `fk'
    }
  }
  if "`wdb_vesbad'" != "" ereturn local boot_ves_failed `wdb_vesbad'


  * -------- header + metadata
  local wdbmodetext = cond("`mode'" == "bayes", "Bayesian cluster bootstrap", "cluster bootstrap")
  local wdbcl `clus'
  if "`wdbcl'" == "" {
    local wdbmodetext = cond("`mode'" == "bayes", "Bayesian bootstrap", "bootstrap")
    local wdbcl observation-level
  }
  else local wdbcl cluster(`wdbcl')
  * -------- the CI flavors and the percentile p (computed above, before the rewiring
  * loop that consumes them). Posted here, after the repost, alongside the other
  * bootstrap surfaces. `ereturn repost' preserves existing e() entries, so the order
  * relative to 6681 is not load-bearing; keeping them together is for legibility
  local obn : colfullnames `obsb'
  foreach cm in cin cip cib {
    matrix colnames ``cm'' = `obn'
    matrix rownames ``cm'' = ll ul
  }
  matrix colnames `cipp' = `obn'
  matrix colnames `cbp' = `obn'
  matrix colnames `cz0' = `obn'
  ereturn matrix boot_ci_normal = `cin'
  ereturn matrix boot_ci_percentile = `cip'
  ereturn matrix boot_ci_bc = `cib'
  ereturn matrix boot_p_percentile = `cipp'
  * the bootstrap analogue of the randomization-inference tail record - the one-sided percentile shares
  * about 0, the Monte-Carlo se of the percentile p and its level() Clopper-Pearson interval,
  * hidden, by name
  tempname wdbpt
  mata: wooldid_bootptails("`acc'", "`obsb'", `level', "`wdbpt'")
  cap matrix colnames `wdbpt' = `: colnames e(boot_p_percentile)'
  matrix rownames `wdbpt' = p_lo p_hi se_p cp_lo cp_hi
  ereturn hidden matrix boot_ptails = `wdbpt'
  ereturn matrix boot_p_bc = `cbp'
  ereturn matrix boot_z0 = `cz0'
  * disclose the withheld bias-corrected family. A column whose completed draws all sit on one
  * side of the observed estimate has z0 = invnormal(0) or invnormal(1), which is undefined, so
  * wooldid_bootci leaves that column's z0, BC interval and BC p missing - and the BCa twin with
  * them, since it starts from the same z0 - while the percentile and Wald families stand.
  * Read the posted matrices, not `cz0'/`cip': `ereturn matrix' moved those. The discriminator
  * is a live percentile endpoint; a column with fewer than 2 available reps or no dispersion
  * carries no bootstrap inference at all and is not a BC withholding. Named columns rather than
  * a bare flag: the caution scrolls away, the macro survives a replay.
  * The remedy clause is qualified rather than flat. "A larger reps() makes a one-sided draw set
  * less likely" holds only when the cause is sampling noise about the estimate; when the
  * replication distribution is displaced from the estimate the draws are one-sided at every
  * reps(), and flat advice would send a user to spend hours of replications on an interval that
  * would still exclude their own estimate. The same sentence in the sthlp bootcitype() entry
  * carries the qualification; keep the two in step
  tempname wdbz0m wdbpcm
  matrix `wdbz0m' = e(boot_z0)
  matrix `wdbpcm' = e(boot_ci_percentile)
  local wdb_bcn : colnames `wdbz0m'
  local wdb_bcbad
  forval wdbk = 1/`=colsof(`wdbz0m')' {
    if missing(`wdbz0m'[1,`wdbk']) & !missing(`wdbpcm'[1,`wdbk']) {
      local wdb_bcw : word `wdbk' of `wdb_bcn'
      local wdb_bcbad `wdb_bcbad' `wdb_bcw'
    }
  }
  if "`wdb_bcbad'" != "" {
    ereturn local boot_bc_absent `wdb_bcbad'
    wooldid_lead dis as text "{p 0 4 2}Caution: bias-corrected (and any BCa) p-values and intervals are missing for `wdb_bcbad': every completed replicate fell on one side of the estimate.{p_end}"
  }
  if `wdbbca' {
    matrix colnames `ciba' = `obn'
    matrix rownames `ciba' = ll ul
    matrix colnames `cbap' = `obn'
    matrix colnames `cacc' = `obn'
    ereturn matrix boot_ci_bca = `ciba'
    ereturn matrix boot_p_bca = `cbap'
    ereturn matrix boot_accel = `cacc'
    mata: st_local("wdbjkn", strofreal(sum(rowmissing(st_matrix("`jkacc'")) :== 0)))
    ereturn scalar boot_jk_completed = `wdbjkn'
    if `wdbjkn' < rowsof(`jkacc') wooldid_lead dis as text "{p 0 4 2}Caution: `=rowsof(`jkacc') - `wdbjkn'' of `=rowsof(`jkacc')' delete-one-cluster jackknife fits failed; the BCa acceleration uses the clusters that fitted.{p_end}"
    if `wdbbcamiss' > 0 & "`bdisp'" == "bca" wooldid_lead dis as text "{p 0 4 2}Caution: `wdbbcamiss' reported coefficient(s) had no usable BCa family, so their p-value and interval are blank.{p_end}"
  }
  * e(p), e(ci_l), e(ci_u): the displayed family, harvested above from the printed tables.
  * estout reads posted e(p)/e(ci_l)/e(ci_u) ahead of anything derived from e(V) (its own bVs2
  * list), so esttab tables this run's printed p-values and intervals rather than deriving the
  * Wald family from e(V), on every bootstrap() run, as wooldid_riwire does under randinf().
  * e(V) is unchanged: esttab's se and t columns, coefplot, honestdid, test and lincom still read
  * the standard-deviation family from it. Under bootcitype(wald) the
  * numbers are those esttab would derive from e(V) and e(df_r) anyway
  matrix colnames `wdbep' = `obn'
  matrix colnames `wdbel' = `obn'
  matrix colnames `wdbeu' = `obn'
  matrix rownames `wdbep' = p
  matrix rownames `wdbel' = ll
  matrix rownames `wdbeu' = ul
  ereturn matrix p = `wdbep'
  ereturn matrix ci_l = `wdbel'
  ereturn matrix ci_u = `wdbeu'

  * the bootstrap simultaneous band, opt-in. built from the same accumulator as the coefficient
  * tables, after they are rewired, so the band and the printed pointwise intervals come
  * from one set of replications

  ereturn hidden local wdid_vcespec "`wdbmodetext', `wdbcl'"
  * the bootstrap engine posts the full replication covariance, unless the repost failed
  * (recorded as e(boot_v_posted) = 0), in which case whatever e(V) held before still stands. On that
  * fallback the matrix left standing may be the spliced one the worker built, so read the
  * label back rather than demoting it to analytic-diagonal - the wooldid_riwire twin does
  * exactly the same
  local wdb_vs0 "`e(wdid_vcvstate)'"
  ereturn hidden local wdid_vcvstate = cond(`wdb_vposted', "bootstrap", cond(`wdb_hadv', cond("`wdb_vs0'" == "analytic-blocks", "analytic-blocks", "analytic-diagonal"), "absent"))
  * Stata's own bootstrap prefix labels the variance this way
  if `wdb_vposted' {
    ereturn local vce bootstrap
    ereturn local vcetype Bootstrap
  }
  ereturn local boot_method `mode'
  ereturn scalar boot_reps = `reps'
  ereturn scalar boot_completed = `done'
  ereturn scalar boot_failed = `fail'
  ereturn scalar boot_level = `level'
  ereturn local boot_stat `wdblab'
  ereturn local boot_citype `bdisp'
  * the bootstrap simultaneous band
  if "`sb'" != "" wooldid_esband , mode(bootstrap) level(`level') sgl(`sgl') acc(`acc') obsb(`obsb')
  local wdbdfr0 = e(df_r)
  * the analytic residual df is preserved whatever bootdf() says, matching the analytic
  * covariances, which are kept unconditionally too; the help promises it that way
  if `wdbdfr0' < . ereturn hidden scalar df_r_analytic = `wdbdfr0'
  if `wdbdf' < . {
    ereturn scalar boot_df = `wdbdf'
    * align e(df_r) with the reference distribution actually used, so that test and
    * lincom run by hand on the bootstrap covariance reproduce the reported p-values
    ereturn scalar df_r = `wdbdf'
  }
  else {
    * the reported statistic is z / chi-squared here, so a finite e(df_r) inherited from
    * the analytic fit would send a hand-run test or lincom to a t/F metric on the
    * BOOTSTRAP covariance and disagree with the printed p (measured on a 12-cluster run:
    * test reported 1.781e-11 against a printed p of 0 to 14 decimal places). blanking it
    * sends test and lincom to chi-squared/z, which reproduces the printed values; the
    * analytic value is kept as a hidden twin, the way e(V_analytic) preserves the
    * analytic covariance
    ereturn scalar df_r = .
  }
  ereturn scalar boot_N_V = `wdb_nlw'
  ereturn scalar boot_v_posted = `wdb_vposted'
  if "`rseed'" != "" ereturn local boot_seed `rseed'
  * bias = replicate mean - observed (official convention)
  tempname wdbbias
  matrix `wdbbias' = `bmean' - `obsb'
  matrix colnames `wdbbias' = `obn'
  ereturn matrix bias_boot = `wdbbias'

  tempname bmn
  matrix `bmn' = `bmean'
  matrix colnames `bmn' = `obn'
  ereturn matrix b_boot = `bmn'
  tempname bcn
  matrix `bcn' = `bcnt'
  matrix colnames `bcn' = `obn'
  ereturn matrix boot_navail = `bcn'
  * the vector the bias-corrected families rank the draws against: the observed estimates
  tempname bcm
  matrix `bcm' = `obsb'
  cap ereturn hidden matrix boot_comparator = `bcm'
  * above c(max_matdim) COMPLETED replications (Stata's limit on the rows of a matrix: 65,534
  * on Stata/MP) e(bootdist) is not posted at all (not truncated). bootsave() writes from the
  * accumulators and is NOT subject to the cap, which is the route for a user who needs the
  * draws from a very large run. The shell cautions when the cap withholds the matrix, below
  * the result tables, keyed on the same count (test/check_validate_sync.py pins the cap at
  * every site). A posted draw matrix of many rows is costly to copy: every later
  * estimates store, and the hold the shell takes of the caller's e() at the top of the next
  * wooldid call, copies its row names, measured at about 0.4 s for 10,000 rows and 38 s for
  * 65,534 rows per matrix
  if `done' <= c(max_matdim) {
    tempname bdist
    mata: wooldid_bootdist("`acc'", "`bdist'")
    cap matrix colnames `bdist' = `obn'
    cap ereturn matrix bootdist = `bdist'
  }
end


* ============================================================================
* subprograms: Roth (2022) pre-trend power diagnostics.
* Implemented as subprograms because wooldid_worker sits close to Stata's
* per-program compiled-size ceiling (verified: sizable inline additions make
* the ado fail to load with r(1000)).
* ============================================================================

* parse-time validation for pretrendtest()
cap prog drop wooldid_ptpcheck
prog def wooldid_ptpcheck
version 16.0
  syntax , [levels(numlist) esf(string) impv(string) espre(string) tt(string) att(string) att_it(string) att_i(string) att_itime(string)]
  if "`impv'" != "" {
    dis as error "{p 0 4 2}Error: pretrendtest() is not compatible with impvalues.{p_end}"
    exit 198
  }
  * timetrends absorbs a linear trend in each cohort's path, so the trends the diagnostics
  * hypothesize cannot appear in the coefficients they read
  if "`tt'" != "" {
    dis as error "{p 0 4 2}Error: pretrendtest() is not compatible with timetrends.{p_end}"
    exit 198
  }
  * the diagnostics test the event studies of att and att_it (ame and ame_it under contreat()),
  * each against its pooled estimate, so a run that types only att_i or att_itime has no family
  * to test. The four estimands arrive as typed; with none typed the run defaults to att
  if "`att'`att_it'" == "" & "`att_i'`att_itime'" != "" {
    dis as error "{p 0 4 2}Error: pretrendtest() requires att or att_it.{p_end}"
    exit 198
  }
  if "`esf'" == "" {
    dis as error "{p 0 4 2}Error: pretrendtest() requires esfixedbaseperiod.{p_end}"
    exit 198
  }
  if `espre' <= 0 {
    dis as error "{p 0 4 2}Error: pretrendtest() requires esprelength() of at least 1.{p_end}"
    exit 198
  }
  foreach ptpl of local levels {
    if `ptpl' > 0 & `ptpl' < 1 {
      dis as error "{p 0 4 2}Error: pretrendtest() takes power levels in percent terms (for example 80, not .8).{p_end}"
      exit 198
    }
    if `ptpl' != int(`ptpl') | `ptpl' <= 5 | `ptpl' >= 100 {
      dis as error "{p 0 4 2}Error: pretrendtest() power levels must be integers in (5,100).{p_end}"
      exit 198
    }
  }
end

* pretrendtest()'s covariance of the pre-treatment event-study coefficients with the family's pooled
* estimate on the analytic path, posted as the hidden row vector e(wdid_ptpcov_<family>) (1 x k, the
* pre-treatment labels of e(b_es_<family>)) that wooldid_ptp reads for the biases conditional on
* passing the pre-test. It is J_es e(V) J_pool', the delta-method covariance margins forms its own
* r(V) from: J the margins Jacobians of the event-study call and the pooled-estimate call, e(V) the
* regression's, so the same covariance the tables' standard errors use. Called by wooldid_worker in
* three steps, each a one-line call (the worker is at the compiled-size ceiling):
*   m(j), right after a pooled-estimate margins call: keeps row r() of r(Jacobian), with the
*     estimate and its variance, in matrix j(), when J e(V) J' reproduces that row's r(V); else drops j()
*   m(v), right after an event-study margins call (estimates from column r() on, labels l()): when
*     i() names the same item twice and J_es e(V) J_es' reproduces r(V) over those columns, keeps
*     in c() the pre-treatment rows: their covariances with the pooled estimate, the coefficients and
*     their covariance block. i() is (item, event-study family): under att_i or att_itime without att_it
*     the att_it event study is computed with no pooled att_it, and then nothing is kept
*   m(post), after the results are posted: c() names the kept matrices of att att_it ame ame_it, in
*     that order; each family posts its covariances when the kept coefficients, their covariance
*     block, the estimate and its standard error match e(b_es_*), e(V_es_*) and the e(wdidmainresults)
*     main row (an ame family under cell containment posts no e(V_es_*) and so gets none)
* Only matrix commands and Mata run in m(j) and m(v), so the r() the worker reads next is untouched
cap prog drop wooldid_ptpcv
prog def wooldid_ptpcv, eclass
version 16.0
  syntax , m(string) [j(name) r(string) c(string) l(string) i(string)]
  if "`m'" == "j" {
    cap matrix drop `j'
    cap mata: wooldid_ptpcvj(`r', "`j'")
    exit
  }
  if "`m'" == "v" {
    cap matrix drop `c'
    if "`: word 1 of `i''" != "`: word 2 of `i''" exit
    cap confirm matrix `j'
    if _rc exit
    cap mata: wooldid_ptpcvv("`j'", `r', tokens(st_local("l")), "`c'")
    exit
  }
  if "`m'" != "post" exit
  local fams att att_it ame ame_it
  forval q = 1/4 {
    local f : word `q' of `fams'
    local cm : word `q' of `c'
    cap confirm matrix `cm'
    if _rc continue
    cap confirm matrix e(b_es_`f')
    if _rc continue
    cap confirm matrix e(V_es_`f')
    if _rc continue
    tempname MR o
    matrix `MR' = e(wdidmainresults)
    local rr = rownumb(`MR', "main:`f'")
    if `rr' >= . continue
    cap mata: wooldid_ptpcvp("`cm'", st_matrix("e(b_es_`f')"), st_matrix("e(V_es_`f')"), st_matrixcolstripe("e(b_es_`f')")[., 2]', st_matrix("`MR'")[`rr', 1..2], "`o'")
    cap confirm matrix `o'
    if _rc continue
    ereturn hidden matrix wdid_ptpcov_`f' = `o'
  }
end

* the pretrendtest() diagnostics: wooldid_ptprun below, called with the caller's options. Its
* callers run it under cap noi. The worker's analytic call carries on to the rest of the output
* when it fails, so a failure there ends with the blank line a printed block ends with, after the
* error text. The other two calls add none: the hbaronly pass runs under bootstrap() before the
* tables and their spacing, and the shell's bootstrap call (hba(), hbi()) stops the run on the
* error. The return code passes through unchanged
cap prog drop wooldid_ptp
prog def wooldid_ptp, eclass
version 16.0
  local wdptpargs `"`0'"'
  syntax , [hba(string) hbi(string) HBARonly *]
  cap noi wooldid_ptprun `wdptpargs'
  local wdptprc = _rc
  if `wdptprc' != 0 {
    if `"`hba'`hbi'`hbaronly'"' == "" dis as result " "
    exit `wdptprc'
  }
end

* compute + ereturn the diagnostics, then print them through wooldid_ptpshow. Runs AFTER the
* ereturn post, so it may only use r-class data commands and matrix algebra (an estimation
* command here would wipe the posted e()). All inputs arrive as passed tempvar names or e()
* objects.
cap prog drop wooldid_ptprun
prog def wooldid_ptprun, eclass
version 16.0
  syntax , levels(numlist) [esrel(string) dfr(string) tvar(string) ttrevar(string) ivar(string) wvar(string) hba(string) hbi(string) HBARonly level(real 95)]

  * duplicate power levels (e.g. pretrendtest(80 80)) would otherwise be processed
  * twice, yielding a duplicated row in e(roth_power_*) and in the displayed table;
  * keep the first occurrence of each level, preserving the order given
  local levels : list uniq levels

  local ptpref = `esrel'
  * degrees of freedom: use the regression's residual df when available (t and F
  * distributions, matching the critical values wooldid's own tables
  * use); fall back to normal / chi-squared otherwise (e.g. poisson: ppmlhdfe posts no e(df_r))
  local ptpdfok 0
  if "`dfr'" != "" & "`dfr'" != "." {
    if real("`dfr'") > 0 & real("`dfr'") < . local ptpdfok 1
  }
  if `ptpdfok' local ptpcrit = invttail(`dfr', (100 - `level')/200)
  else local ptpcrit = invnormal(1 - (100 - `level')/200)
  * the NIS (any-pre-period-individually-significant) pre-test gets its own critical value,
  * level()-independent. ptpcrit above is a confidence level and belongs to the slope
  * interval; the NIS threshold is a test size, and the mdt_joint leg below is hard-coded at
  * .95, so letting level() move one and not the other would power the two detectable-trend
  * columns of one table at different sizes. it is the normal critical value whether or not
  * the regression has residual df: the NIS size, the mdt_indiv bisection and the boundary rule
  * below evaluate it under the normal law (mvnormalcvqp, or wooldid_ptpqmc above four
  * pre-treatment coefficients), so the pre-test is under the
  * normal reference throughout, which is Roth's pretrends convention. written as
  * (100 - 95)/200 rather than .025 so that with no residual df at c(level) = 95 the
  * expression is character-identical to ptpcrit's and those baselines cannot shift by an ulp
  local ptpniscrit = invnormal(1 - (100 - 95)/200)

  * hbar: estimand-weighted mean post-treatment relative period over the FULL post
  * support of the estimation sample - the pooled estimands aggregate over all post
  * cells (subpop t >= onset), not only the reported event-study window, and using the
  * reported window instead understates the implied bias whenever espostlength is
  * smaller than the largest post relative period
  * BOOTSTRAP PATH: hba()/hbi() carry the two hbar scalars already computed at worker
  * level, so the whole data block below is skipped. It has to be, because `ttrevar' and
  * `wvar' are worker TEMPVARS (ado ~437 and ~348) that Stata drops when the worker
  * exits - and under bootstrap this program is called from the shell, afterwards, so
  * that it reads the bootstrap e(V_es_*) rather than the analytic one it would have
  * seen inside the worker. Everything below this block is pure algebra on
  * e(b_es_*)/e(V_es_*) plus these two scalars
  tempname ptpLa ptpLi
  if "`hba'" != "" | "`hbi'" != "" {
    local ptphbar_att = cond("`hba'" == "" | "`hba'" == ".", ., real("`hba'"))
    local ptphbar_it  = cond("`hbi'" == "" | "`hbi'" == ".", ., real("`hbi'"))
  }
  else {
  tempvar ptprely ptpwa ptppost ptpnum
  qui gen double `ptprely' = `tvar' - `ttrevar'
  qui gen double `ptpwa' = `wvar'
  qui gen byte `ptppost' = e(sample) & `ttrevar' != . & `ptprely' >= 0 & `ptprely' < .
  qui gen double `ptpnum' = `ptpwa' * `ptprely' if `ptppost'
  qui sum `ptpnum' if `ptppost', meanonly
  local ptphnum = r(sum)
  qui sum `ptpwa' if `ptppost', meanonly
  local ptphbar_att = cond(r(sum) > 0 & r(sum) < ., `ptphnum'/r(sum), .)
  * att_it-family hbar: weight divided by the (i,t) cell weight total, replicating the
  * weight-construction block
  tempvar ptpwpit ptpwit ptpnum2
  qui gegen double `ptpwpit' = total(cond(e(sample), `wvar', 0)), by(`ivar' `tvar')
  qui gen double `ptpwit' = `ptpwa'/`ptpwpit'
  qui replace `ptpwit' = 0 if `ptpwit' == .
  qui gen double `ptpnum2' = `ptpwit' * `ptprely' if `ptppost'
  qui sum `ptpnum2' if `ptppost', meanonly
  local ptphnum2 = r(sum)
  qui sum `ptpwit' if `ptppost', meanonly
  local ptphbar_it = cond(r(sum) > 0 & r(sum) < ., `ptphnum2'/r(sum), .)
  * the same post rows' weight shares by relative period, under each of the two weightings
  * (ptpLa: the att and ame families'; ptpLi: the att_it and ame_it families'), from which the
  * covariance of the pre-treatment coefficients with the pooled estimate is formed below when
  * the event study covers every post-treatment relative period. Not on the bootstrap passes,
  * which read that covariance from the replications
  if "`hbaronly'" == "" {
    cap mata: wooldid_ptplsh("`ptprely'", "`ptpwa'", "`ptppost'", "`ptpLa'")
    cap mata: wooldid_ptplsh("`ptprely'", "`ptpwit'", "`ptppost'", "`ptpLi'")
  }
  cap drop `ptprely' `ptpwa' `ptppost' `ptpnum' `ptpwpit' `ptpwit' `ptpnum2'
  }
  * stash them so the bootstrap path can hand them back in (hidden: an implementation
  * detail, not part of the documented surface). `ereturn repost' preserves e(), so these
  * survive the bootstrap rewiring that happens between the worker and the shell call
  cap ereturn hidden scalar wdid_ptphbar_att = `ptphbar_att'
  cap ereturn hidden scalar wdid_ptphbar_it  = `ptphbar_it'
  * hbaronly: the worker's pass under bootstrap. The two scalars need the worker's
  * tempvars, so they must be computed HERE; the power algebra needs the bootstrap
  * covariance, which does not exist yet, so it must NOT be computed here
  if "`hbaronly'" != "" exit

  * a family skipped below leaves its caution's code in ptpskip (family:code), which is posted
  * as e(wdid_ptpskip) and which wooldid_ptpshow prints, live and on replay, with the other
  * cautions, in family order, before the blocks
  local ptpskip
  * a family is diagnosed only when the run requests its pooled estimate, its main:<family> row of
  * e(wdidmainresults): under att_i or att_itime without att_it the att_it event study (and under
  * contreat() the ame_it one) is estimated with no pooled att_it (ame_it), and that family is left
  * out silently, before any caution. A call with no results matrix (one on planted e(b_es_*))
  * diagnoses every family. The row is looked up by its full name: rownumb() takes a unique
  * abbreviation, so main:att_it would find main:att_itime
  local ptpreq 0
  cap confirm matrix e(wdidmainresults)
  if _rc == 0 {
    local ptpreq 1
    local ptprq : rowfullnames e(wdidmainresults)
  }
  foreach ptpty in att att_it ame ame_it {
    if `ptpreq' {
      if `: list posof "main:`ptpty'" in ptprq' == 0 continue
    }
    * on a bootstrap run, refuse to run on a family with no bootstrap covariance: one whose
    * swap failed (named in e(boot_ves_failed) by wooldid_bootwire; e(V_es_`ptpty') would still
    * be the analytic matrix) or one with no e(V_es_`ptpty') at all. A family the observed run
    * withheld under cell containment and wooldid_bootwire filled from the replications has a
    * bootstrap e(V_es_`ptpty') and no analytic twin, and runs. Families that were never
    * estimated are skipped silently first: the caution is for a family that exists
    cap confirm matrix e(b_es_`ptpty')
    if _rc != 0 continue
    if "`e(boot_method)'" != "" {
      local ptpvbad `e(boot_ves_failed)'
      local ptpvbad : list ptpty in ptpvbad
      cap confirm matrix e(V_es_`ptpty')
      if _rc != 0 | `ptpvbad' {
        local ptpskip `ptpskip' `ptpty':bootv
        continue
      }
    }
    cap confirm matrix e(b_es_`ptpty')
    if _rc != 0 continue
    cap confirm matrix e(V_es_`ptpty')
    if _rc != 0 continue
    tempname ptpb ptpV
    matrix `ptpb' = e(b_es_`ptpty')
    matrix `ptpV' = e(V_es_`ptpty')
    local ptplbl : colnames `ptpb'
    * pre-period indices and the trend vector m = relyr - reference. m is built from
    * the actual labels: under esrelativeto(< -1) the pre relyrs straddle the
    * reference, so m carries BOTH signs - no ordering or sign assumption is safe
    local ptpk 0
    local ptppreidx
    local ptpmvals
    local ptpj 0
    foreach ptpl of local ptplbl {
      local ++ptpj
      if substr("`ptpl'", 1, 3) == "pre" {
        local ++ptpk
        local ptppreidx `ptppreidx' `ptpj'
        local ptpmvals `ptpmvals' `=-real(substr("`ptpl'", 4, .)) - `ptpref''
      }
    }
    if `ptpk' == 0 {
      local ptpskip `ptpskip' `ptpty':nopre
      continue
    }
    tempname ptpS ptpbp ptpm
    matrix `ptpS' = J(`ptpk', `ptpk', 0)
    matrix `ptpbp' = J(`ptpk', 1, 0)
    matrix `ptpm' = J(`ptpk', 1, 0)
    local ptpr 0
    foreach ptpi of local ptppreidx {
      local ++ptpr
      matrix `ptpbp'[`ptpr', 1] = `ptpb'[1, `ptpi']
      local ptpmv : word `ptpr' of `ptpmvals'
      matrix `ptpm'[`ptpr', 1] = `ptpmv'
      local ptpc 0
      foreach ptpi2 of local ptppreidx {
        local ++ptpc
        matrix `ptpS'[`ptpr', `ptpc'] = `ptpV'[`ptpi', `ptpi2']
      }
    }
    * screens, in hazard order: a missing element would make invsym abort the run; a
    * non-positive diagonal (degeneracy sentinel, zero-variance row) would otherwise be
    * silently g-inversed into a plausible-looking wrong number; an inverse that keeps no row,
    * or a linear-trend information m'V^(-1)m that is not positive, would divide by zero in
    * the slope and its standard error. Any of them skips the family with one caution
    local ptpbad 0
    forval ptpr = 1/`ptpk' {
      if missing(`ptpbp'[`ptpr', 1]) local ptpbad 1
      if missing(`ptpS'[`ptpr', `ptpr']) | `ptpS'[`ptpr', `ptpr'] <= 0 local ptpbad 1
      forval ptpc = 1/`ptpk' {
        if missing(`ptpS'[`ptpr', `ptpc']) local ptpbad 1
      }
    }
    tempname ptpSi ptpwork
    if `ptpbad' == 0 {
      matrix `ptpS' = (`ptpS' + `ptpS'')/2
      matrix `ptpSi' = invsym(`ptpS')
      local ptpkeff = `ptpk' - diag0cnt(`ptpSi')
      if `ptpkeff' <= 0 local ptpbad 1
      else {
        matrix `ptpwork' = `ptpm''*`ptpSi'*`ptpm'
        local ptpc2 = `ptpwork'[1, 1]
        if missing(`ptpc2') | `ptpc2' <= 0 local ptpbad 1
      }
    }
    if `ptpbad' {
      local ptpskip `ptpskip' `ptpty':bad
      continue
    }
    matrix `ptpwork' = `ptpm''*`ptpSi'*`ptpbp'
    local ptpslope = `ptpwork'[1, 1]/`ptpc2'
    local ptpse = 1/sqrt(`ptpc2')
    local ptpll = `ptpslope' - `ptpcrit'*`ptpse'
    local ptpul = `ptpslope' + `ptpcrit'*`ptpse'
    matrix `ptpwork' = `ptpbp''*`ptpSi'*`ptpbp'
    local ptpW = `ptpwork'[1, 1]
    if `ptpdfok' local ptpprep = Ftail(`ptpkeff', `dfr', `ptpW'/`ptpkeff')
    else local ptpprep = chi2tail(`ptpkeff', `ptpW')
    local ptphbar `ptphbar_att'
    if "`ptpty'" == "att_it" | "`ptpty'" == "ame_it" local ptphbar `ptphbar_it'

    * NIS setup: the pre-test Roth's pretrends package powers - reject when any pre
    * coefficient is individually significant at the 5% level under the normal reference
    * (normal critical value, normal-law quadrature). That 5% is deliberate and
    * level()-independent: it matches the .95 hard-coded in the mdt_joint leg below and
    * Roth's own pretrends convention, so the two detectable-trend columns power tests of
    * the same size. level() reaches the slope interval (ptpcrit) and nothing here; the
    * threshold below is ptpniscrit
    * exact quadrature cost explodes with dimension (~2.9s per evaluation at k=6, ~85
    * evaluations per power level per type), so it serves k <= 4 only; above that one
    * wooldid_ptpqmc call per type returns the size and every level's mdt_indiv by Genz's
    * quasi-Monte Carlo method (ptpqok, below).
    * Neither runs on a rank-deficient block (keff below k, the block the rank caution names):
    * the size and mdt_indiv are then withheld on both paths. Near that boundary the quadrature
    * can be off by .09 in probability with nothing to flag it, and the values would describe
    * coefficients the slope and the joint test above do not use
    local ptpfull = (`ptpkeff' == `ptpk')
    local ptpnisok = (`ptpk' <= 4 & `ptpfull')
    * why the size or an mdt_indiv is missing, for the line wooldid_ptpshow prints below the table:
    * sing (a singular or rank-deficient block) or acc (the quasi-Monte Carlo accuracy gate).
    * Posted as e(wdid_ptpwhy_<family>) only when one of them withheld a value, so replay prints
    * the same line
    local ptpwhy = cond(`ptpfull', "", "sing")
    local ptpnissize .
    if `ptpnisok' {
      tempname ptpsd ptpmrow
      matrix `ptpsd' = J(1, `ptpk', 0)
      forval ptpr = 1/`ptpk' {
        matrix `ptpsd'[1, `ptpr'] = sqrt(`ptpS'[`ptpr', `ptpr'])
      }
      matrix `ptpmrow' = `ptpm''
      cap mata: st_local("ptpnissize", strofreal(1 - mvnormalcvqp(-`ptpniscrit'*st_matrix("`ptpsd'"), `ptpniscrit'*st_matrix("`ptpsd'"), J(1, `ptpk', 0), vech(st_matrix("`ptpS'"))', 1000), "%21.0g"))
      if _rc != 0 local ptpnisok 0
      else if missing(real("`ptpnissize'")) local ptpnisok 0
    }
    * ptpq is (size, mdt_indiv of each level in `levels'), missing where not computed
    local ptpqok 0
    if `ptpk' > 4 & `ptpfull' {
      tempname ptpq ptpqm
      local ptpqwhy
      cap mata: st_matrix("`ptpq'", wooldid_ptpqmc(st_matrix("`ptpS'"), st_matrix("`ptpm'"), `ptpniscrit', `ptpse', strtoreal(tokens("`levels'")), "`ptpqm'"))
      if _rc == 0 {
        if !missing(`ptpq'[1, 1]) local ptpqok 1
        local ptpwhy `ptpqwhy'
      }
    }

    local ptpnlev : word count `levels'
    tempname ptpmat
    matrix `ptpmat' = J(`ptpnlev', 5, .)
    local ptprn
    local ptplr 0
    foreach ptplev of local levels {
      local ++ptplr
      local ptprn `ptprn' p`ptplev'
      matrix `ptpmat'[`ptplr', 1] = `ptplev'
      * Wald-based minimum detectable trend: powers the joint pre-trend test above,
      * using the F distribution with the regression's residual df (a chi-squared
      * shortcut is optimistic by ~25 percent at 10 clusters)
      if `ptpdfok' local ptplam = npnF(`ptpkeff', `dfr', invF(`ptpkeff', `dfr', .95), 1 - `ptplev'/100)
      else local ptplam = npnchi2(`ptpkeff', invchi2(`ptpkeff', .95), 1 - `ptplev'/100)
      if !missing(`ptplam') {
        matrix `ptpmat'[`ptplr', 2] = sqrt(`ptplam'/`ptpc2')
        if !missing(`ptphbar') matrix `ptpmat'[`ptplr', 4] = sqrt(`ptplam'/`ptpc2')*(`ptphbar' - `ptpref')
      }
      * NIS-based minimum detectable trend, by bisection on the exact rejection
      * probability (deterministic quadrature; self-checked against the target)
      if `ptpnisok' {
        * a requested power level at or below the NIS test's null rejection rate (its size) is
        * achieved by a zero trend - the mathematically exact boundary answer, rather than a missing
        * cell indistinguishable from a numerical failure
        if `ptplev'/100 <= real("`ptpnissize'") {
          matrix `ptpmat'[`ptplr', 3] = 0
          if !missing(`ptphbar') matrix `ptpmat'[`ptplr', 5] = 0
        }
        if `ptplev'/100 > real("`ptpnissize'") {
          local ptpglo = 0
          local ptpghi = 8*`ptpse'
          local ptpiter 0
          local ptppw 0
          while `ptppw' < `ptplev'/100 & `ptpiter' < 60 {
            local ptpghi = 2*`ptpghi'
            cap mata: st_local("ptppw2", strofreal(1 - mvnormalcvqp(-`ptpniscrit'*st_matrix("`ptpsd'"), `ptpniscrit'*st_matrix("`ptpsd'"), `ptpghi'*st_matrix("`ptpmrow'"), vech(st_matrix("`ptpS'"))', 1000), "%21.0g"))
            if _rc != 0 local ptpiter 999
            else local ptppw = real("`ptppw2'")
            local ++ptpiter
          }
          if `ptpiter' < 999 {
            forval ptpbi = 1/80 {
              local ptpgmid = (`ptpglo' + `ptpghi')/2
              cap mata: st_local("ptppw2", strofreal(1 - mvnormalcvqp(-`ptpniscrit'*st_matrix("`ptpsd'"), `ptpniscrit'*st_matrix("`ptpsd'"), `ptpgmid'*st_matrix("`ptpmrow'"), vech(st_matrix("`ptpS'"))', 1000), "%21.0g"))
              if _rc == 0 {
                if real("`ptppw2'") < `ptplev'/100 local ptpglo = `ptpgmid'
                else local ptpghi = `ptpgmid'
              }
            }
            local ptpgn = (`ptpglo' + `ptpghi')/2
            cap mata: st_local("ptppw2", strofreal(1 - mvnormalcvqp(-`ptpniscrit'*st_matrix("`ptpsd'"), `ptpniscrit'*st_matrix("`ptpsd'"), `ptpgn'*st_matrix("`ptpmrow'"), vech(st_matrix("`ptpS'"))', 1000), "%21.0g"))
            if _rc == 0 {
              if abs(real("`ptppw2'") - `ptplev'/100) < 1e-4 {
                matrix `ptpmat'[`ptplr', 3] = `ptpgn'
                if !missing(`ptphbar') matrix `ptpmat'[`ptplr', 5] = `ptpgn'*(`ptphbar' - `ptpref')
              }
            }
          }
        }
      }
      else if `ptpqok' {
        * above four pre-treatment coefficients the cell is wooldid_ptpqmc's (computed above, under
        * the same boundary rule)
        matrix `ptpmat'[`ptplr', 3] = `ptpq'[1, 1 + `ptplr']
        if !missing(`ptpq'[1, 1 + `ptplr']) & !missing(`ptphbar') matrix `ptpmat'[`ptplr', 5] = `ptpq'[1, 1 + `ptplr']*(`ptphbar' - `ptpref')
      }
    }
    matrix rownames `ptpmat' = `ptprn'
    matrix colnames `ptpmat' = power mdt_joint mdt_indiv bias_joint bias_indiv

    * the pre-tests' conditional moments at each level's detectable trends. ptpmom, one row per
    * level: P(pass the individual-coefficient pre-test) at mdt_indiv, then E[b_pre | pass] (k
    * values, in pre-period order), missing where mdt_indiv is or a value is not computed. Exact
    * up to four pre-treatment coefficients (wooldid_ptptal, at the stored mdt_indiv), and from
    * wooldid_ptpqmc's moment pass above that. At mdt_indiv = 0 the probability is 1 - size and the
    * mean is 0 exactly, the box being symmetric about a zero mean. ptpmomj, for the joint test at
    * mdt_joint: R, with E[b_pre | pass] = mdt_joint*m*R under the normal law (R the ratio of the
    * noncentral chi2 probabilities on keff + 2 and keff df below the test's threshold on W,
    * keff*Fcrit or the chi2 critical value), then P(pass) at mdt_joint and at no trend under the law
    * the joint power uses (noncentral F on the residual df, or chi2)
    tempname ptpmom ptpmomj ptpmr
    matrix `ptpmom' = J(`ptpnlev', 1 + `ptpk', .)
    matrix `ptpmomj' = J(`ptpnlev', 3, .)
    if `ptpdfok' local ptpcj = `ptpkeff'*invF(`ptpkeff', `dfr', .95)
    else local ptpcj = invchi2(`ptpkeff', .95)
    forval ptplr = 1/`ptpnlev' {
      if !missing(`ptpmat'[`ptplr', 2]) {
        local ptplamj = (`ptpmat'[`ptplr', 2])^2*`ptpc2'
        matrix `ptpmomj'[`ptplr', 1] = nchi2(`ptpkeff' + 2, `ptplamj', `ptpcj')/nchi2(`ptpkeff', `ptplamj', `ptpcj')
        if `ptpdfok' {
          matrix `ptpmomj'[`ptplr', 2] = nF(`ptpkeff', `dfr', `ptplamj', invF(`ptpkeff', `dfr', .95))
          matrix `ptpmomj'[`ptplr', 3] = F(`ptpkeff', `dfr', invF(`ptpkeff', `dfr', .95))
        }
        else {
          matrix `ptpmomj'[`ptplr', 2] = nchi2(`ptpkeff', `ptplamj', invchi2(`ptpkeff', .95))
          matrix `ptpmomj'[`ptplr', 3] = chi2(`ptpkeff', invchi2(`ptpkeff', .95))
        }
      }
      if missing(`ptpmat'[`ptplr', 3]) continue
      if `ptpmat'[`ptplr', 3] == 0 {
        if `ptpnisok' matrix `ptpmom'[`ptplr', 1] = 1 - real("`ptpnissize'")
        else matrix `ptpmom'[`ptplr', 1] = 1 - `ptpq'[1, 1]
        forval ptpc = 1/`ptpk' {
          matrix `ptpmom'[`ptplr', 1 + `ptpc'] = 0
        }
      }
      else if `ptpnisok' {
        cap mata: st_matrix("`ptpmr'", wooldid_ptptal(st_matrix("`ptpS'"), st_matrix("`ptpmat'")[`ptplr', 3]*st_matrix("`ptpmrow'"), -`ptpniscrit'*st_matrix("`ptpsd'"), `ptpniscrit'*st_matrix("`ptpsd'")))
        if _rc == 0 {
          forval ptpc = 1/`=1 + `ptpk'' {
            matrix `ptpmom'[`ptplr', `ptpc'] = `ptpmr'[1, `ptpc']
          }
        }
      }
      else if `ptpqok' {
        cap confirm matrix `ptpqm'
        if _rc == 0 {
          matrix `ptpmom'[`ptplr', 1] = `ptpqm'[`ptplr', 1]
          forval ptpc = 1/`ptpk' {
            matrix `ptpmom'[`ptplr', 1 + `ptpc'] = `ptpqm'[`ptplr', 2 + `ptpc']
          }
        }
      }
    }

    * v = Cov(b_pre, the family's pooled estimate), k x 1, for the biases conditional on passing
    * (Roth 2022, Prop. 1). ptpvsrc says where it came from: boot, the bootstrap e(V) (its
    * main_<family> row against the ES_<family>_pre* columns, the covariance of the replications,
    * as the bootstrap e(V_es_*) is); cov, the analytic e(wdid_ptpcov_<family>), read by column
    * name; full, V_es[pre, post]*l when the event study's post window covers every post
    * relative period of the sample, l the post rows' weight shares by relative period, used only
    * when l'b_post and sqrt(l'V_es l) reproduce the reported estimate and standard error; none
    * otherwise, and then the conditional biases are not computed. A bootstrap run takes only
    * the bootstrap value, so that v and S come from the same replications; a main_<family>
    * column with no bootstrap variance carries a non-positive sentinel on the diagonal and zeros
    * beside it, so it is refused
    tempname ptpv
    local ptpvsrc none
    if "`e(boot_method)'" != "" {
      tempname ptpEV
      matrix `ptpEV' = e(V)
      local ptpia = colnumb(`ptpEV', "main_`ptpty'")
      if `ptpia' < . {
        if `ptpEV'[`ptpia', `ptpia'] > 0 & `ptpEV'[`ptpia', `ptpia'] < . {
          matrix `ptpv' = J(`ptpk', 1, .)
          local ptpvok 1
          local ptpr 0
          foreach ptpi of local ptppreidx {
            local ++ptpr
            local ptpic = colnumb(`ptpEV', "ES_`ptpty'_`: word `ptpi' of `ptplbl''")
            if `ptpic' >= . local ptpvok 0
            else matrix `ptpv'[`ptpr', 1] = `ptpEV'[`ptpic', `ptpia']
            if missing(`ptpv'[`ptpr', 1]) local ptpvok 0
          }
          if `ptpvok' local ptpvsrc boot
        }
      }
    }
    else {
      cap confirm matrix e(wdid_ptpcov_`ptpty')
      if _rc == 0 {
        tempname ptpcv
        matrix `ptpcv' = e(wdid_ptpcov_`ptpty')
        matrix `ptpv' = J(`ptpk', 1, .)
        local ptpvok = (rowsof(`ptpcv') == 1)
        local ptpr 0
        foreach ptpi of local ptppreidx {
          local ++ptpr
          local ptpic = colnumb(`ptpcv', "`: word `ptpi' of `ptplbl''")
          if `ptpic' >= . | `ptpvok' == 0 local ptpvok 0
          else matrix `ptpv'[`ptpr', 1] = `ptpcv'[1, `ptpic']
          if missing(`ptpv'[`ptpr', 1]) local ptpvok 0
        }
        if `ptpvok' local ptpvsrc cov
      }
      if "`ptpvsrc'" == "none" {
        * a partly filled ptpv from the branch above must not pass for the identity's result
        cap matrix drop `ptpv'
        local ptpLn `ptpLa'
        if "`ptpty'" == "att_it" | "`ptpty'" == "ame_it" local ptpLn `ptpLi'
        tempname ptpMR
        matrix `ptpMR' = e(wdidmainresults)
        local ptprm = rownumb(`ptpMR', "main:`ptpty'")
        cap confirm matrix `ptpLn'
        if _rc == 0 & `ptprm' < . {
          cap mata: wooldid_ptpfull(st_matrix("`ptpb'"), st_matrix("`ptpV'"), tokens(st_local("ptplbl")), st_matrix("`ptpLn'"), st_matrix("`ptpMR'")[`ptprm', 1..2], "`ptpv'")
          if _rc == 0 {
            cap confirm matrix `ptpv'
            if _rc == 0 local ptpvsrc full
          }
        }
      }
    }

    * the two bias columns become the biases conditional on passing the pre-test (wooldid_ptpcb),
    * and ptpub keeps the unconditional g*(hbar - ref) of both. The columns are cleared first, so
    * a failed computation leaves them missing rather than unconditional
    tempname ptpub ptpcbm
    matrix `ptpub' = J(`ptpnlev', 2, .)
    forval ptplr = 1/`ptpnlev' {
      matrix `ptpub'[`ptplr', 1] = `ptpmat'[`ptplr', 4]
      matrix `ptpub'[`ptplr', 2] = `ptpmat'[`ptplr', 5]
      matrix `ptpmat'[`ptplr', 4] = .
      matrix `ptpmat'[`ptplr', 5] = .
    }
    local ptpvn
    if "`ptpvsrc'" != "none" local ptpvn `ptpv'
    cap mata: wooldid_ptpcb(st_matrix("`ptpmat'"), st_matrix("`ptpub'"), st_matrix("`ptpmom'"), st_matrix("`ptpmomj'"), "`ptpvn'", st_matrix("`ptpSi'"), st_matrix("`ptpm'"), "`ptpcbm'")
    if _rc == 0 {
      forval ptplr = 1/`ptpnlev' {
        matrix `ptpmat'[`ptplr', 4] = `ptpcbm'[`ptplr', 1]
        matrix `ptpmat'[`ptplr', 5] = `ptpcbm'[`ptplr', 2]
      }
    }
    matrix rownames `ptpub' = `ptprn'
    matrix colnames `ptpub' = bias_joint bias_indiv

    * likelihood ratios and Bayes factors at the detectable trends, one row per level. The
    * likelihood ratio at trend g, phi(b_pre; g*m, S)/phi(b_pre; 0, S), is exp(g*(slope -
    * g/2)/se^2) in the slope fit's own terms (pretrends' LR). The Bayes factor is P(pass | g)/
    * P(pass | 0): for the individual-coefficient pre-test from the computed pass probabilities
    * (1 at mdt_indiv = 0), for the joint test under the law its power uses. Missing where the
    * trend is
    tempname ptpev
    matrix `ptpev' = J(`ptpnlev', 4, .)
    forval ptplr = 1/`ptpnlev' {
      if !missing(`ptpmat'[`ptplr', 2]) {
        matrix `ptpev'[`ptplr', 1] = exp(`ptpmat'[`ptplr', 2]*(`ptpslope' - `ptpmat'[`ptplr', 2]/2)/`ptpse'^2)
        matrix `ptpev'[`ptplr', 3] = `ptpmomj'[`ptplr', 2]/`ptpmomj'[`ptplr', 3]
      }
      if !missing(`ptpmat'[`ptplr', 3]) {
        matrix `ptpev'[`ptplr', 2] = exp(`ptpmat'[`ptplr', 3]*(`ptpslope' - `ptpmat'[`ptplr', 3]/2)/`ptpse'^2)
        if `ptpmat'[`ptplr', 3] == 0 matrix `ptpev'[`ptplr', 4] = 1
        else if `ptpnisok' matrix `ptpev'[`ptplr', 4] = `ptpmom'[`ptplr', 1]/(1 - real("`ptpnissize'"))
        else if `ptpqok' matrix `ptpev'[`ptplr', 4] = `ptpmom'[`ptplr', 1]/(1 - `ptpq'[1, 1])
      }
    }
    matrix rownames `ptpev' = `ptprn'
    matrix colnames `ptpev' = lr_joint lr_indiv bf_joint bf_indiv

    * the expected event study after passing the individual-coefficient pre-test (pretrends'
    * meanAfterPretesting), at each level's mdt_indiv, built by wooldid_ptppath, with each
    * coefficient's interval as the family's event-study table prints it: the lb<level>/ub<level>
    * columns of e(wdidmainresults), the pointwise pair (not the _sb band, which the figures read
    * from e(esband_*)). Posted only when some level has an mdt_indiv
    local ptppathok 0
    forval ptplr = 1/`ptpnlev' {
      if !missing(`ptpmat'[`ptplr', 3]) local ptppathok 1
    }
    if `ptppathok' {
      local ptppathok 0
      tempname ptpMR2 ptpci ptppath
      matrix `ptpMR2' = e(wdidmainresults)
      local ptplbc .
      local ptpubc .
      local ptpcn : colnames `ptpMR2'
      local ptpj 0
      foreach ptpcc of local ptpcn {
        local ++ptpj
        if substr("`ptpcc'", 1, 2) == "lb" & substr("`ptpcc'", -3, .) != "_sb" & `ptplbc' >= . local ptplbc `ptpj'
        if substr("`ptpcc'", 1, 2) == "ub" & substr("`ptpcc'", -3, .) != "_sb" & `ptpubc' >= . local ptpubc `ptpj'
      }
      matrix `ptpci' = J(2, colsof(`ptpb'), .)
      local ptpj 0
      foreach ptpl of local ptplbl {
        local ++ptpj
        local ptprr = rownumb(`ptpMR2', "ES_`ptpty':`ptpl'")
        if `ptprr' < . & `ptplbc' < . & `ptpubc' < . {
          matrix `ptpci'[1, `ptpj'] = `ptpMR2'[`ptprr', `ptplbc']
          matrix `ptpci'[2, `ptpj'] = `ptpMR2'[`ptprr', `ptpubc']
        }
      }
      cap mata: wooldid_ptppath(st_matrix("`ptpb'"), st_matrix("`ptpV'"), tokens(st_local("ptplbl")), `ptpref', st_matrix("`ptpci'"), st_matrix("`ptpmat'")[., 3], st_matrix("`ptpmom'"), st_matrix("`ptpSi'"), "`ptppath'", "`levels'")
      if _rc == 0 {
        cap confirm matrix `ptppath'
        if _rc == 0 local ptppathok 1
      }
    }

    * ereturns (matrix uses copy so the object survives if this block is ever resited)
    cap ereturn matrix roth_power_`ptpty' = `ptpmat', copy
    cap ereturn matrix roth_ubias_`ptpty' = `ptpub', copy
    cap ereturn matrix roth_evid_`ptpty' = `ptpev', copy
    if `ptppathok' cap ereturn matrix roth_path_`ptpty' = `ptppath', copy
    * where the covariance v came from (boot, cov, full or none), for the line the display prints
    * when it was unavailable
    cap ereturn hidden local wdid_ptpvsrc_`ptpty' `ptpvsrc'
    cap ereturn scalar roth_slope_`ptpty' = `ptpslope'
    cap ereturn scalar roth_slope_se_`ptpty' = `ptpse'
    cap ereturn scalar roth_slope_ll_`ptpty' = `ptpll'
    cap ereturn scalar roth_slope_ul_`ptpty' = `ptpul'
    cap ereturn scalar roth_prep_`ptpty' = `ptpprep'
    cap ereturn scalar roth_hbar_`ptpty' = `ptphbar'
    cap ereturn scalar roth_npre_`ptpty' = `ptpk'
    cap ereturn scalar roth_keff_`ptpty' = `ptpkeff'
    if `ptpnisok' cap ereturn scalar roth_nissize_`ptpty' = real("`ptpnissize'")
    if `ptpqok' cap ereturn scalar roth_nissize_`ptpty' = `ptpq'[1, 1]
    if "`ptpwhy'" != "" cap ereturn hidden local wdid_ptpwhy_`ptpty' `ptpwhy'
    * the joint-test statistic, so replay can re-render the F/chi2 line from e()
    cap ereturn scalar roth_W_`ptpty' = `ptpW'
  }
  * completion marker: the caller runs this program under cap noi and every ereturn
  * above is individually cap'd, so an abort partway through the type loop would leave
  * the earlier types' roth_* returns in e() with nothing marking the run incomplete.
  * e(roth_ok) is set only here, after the loop has finished; any roth_* return present
  * without e(roth_ok) therefore identifies a partially populated diagnostics pass.
  cap ereturn scalar roth_ok = 1
  if "`ptpskip'" != "" cap ereturn hidden local wdid_ptpskip `ptpskip'
  * the printed block is built from e() alone, by the program replay calls too, so the live
  * and the replayed output are the same lines
  wooldid_ptpshow
end

* the Roth (2022) pre-trend block, printed from e(roth_*) plus e(df_r) (the joint test's
* residual df, the same value wooldid_ptp was handed) and e(level) (the slope interval's
* level). Called by wooldid_ptprun once every family is posted, and by wooldid_display
* part(roth) on replay. Non-eclass, so it cannot alter the posted results. Cautions first, in
* family order: a family wooldid_ptp skipped (e(wdid_ptpskip), family:code, posted because a
* skipped family posts nothing else); then the two store-state cautions; then one block per
* family, its title followed by its caution when its pre-period block is rank-deficient (from
* e(roth_keff_*) against e(roth_npre_*)). The values are built as trimmed strings and printed as
* SMCL paragraphs with each value inside {bind:}, so a narrow window moves a value to the next line
* whole
cap prog drop wooldid_ptpshow
prog def wooldid_ptpshow
version 16.0
  local skip `e(wdid_ptpskip)'
  local ptpn 0
  foreach ptpty in att att_it ame ame_it {
    cap confirm matrix e(roth_power_`ptpty')
    if _rc == 0 local ++ptpn
  }
  * e(roth_ok) is written after a completed diagnostics pass; wooldid_ptp runs under cap noi
  * with individually-cap'd ereturns, so an abort partway through the family loop leaves
  * earlier families' roth_* in e() with no marker, and that store is not presented as complete
  if `ptpn' > 0 & e(roth_ok) != 1 {
    dis as text "{p 0 4 2}Caution: the stored pretrendtest() diagnostics are incomplete; re-run wooldid to recompute them.{p_end}"
    dis as result " "
    exit
  }
  foreach ptpty in att att_it ame ame_it {
    foreach ptpsk of local skip {
      if "`ptpsk'" == "`ptpty':bootv" dis as text "{p 0 4 2}Caution: the bootstrap event-study covariance is unavailable for `ptpty'; pretrendtest() skipped for `ptpty'.{p_end}"
      if "`ptpsk'" == "`ptpty':nopre" dis as text "{p 0 4 2}Caution: pretrendtest() skipped for `ptpty', for want of pre-treatment coefficients.{p_end}"
      if "`ptpsk'" == "`ptpty':bad" dis as text "{p 0 4 2}Caution: pretrendtest() skipped for `ptpty' - pre-treatment variance-covariance block contains missing or problematic values.{p_end}"
    }
  }
  if `ptpn' == 0 {
    * a run that requests none of the four pooled estimates (att_i or att_itime alone) has no
    * family to diagnose (wooldid_ptp's rule, read from the main:<family> rows by full name), so
    * nothing prints
    local ptpreq 4
    cap confirm matrix e(wdidmainresults)
    if _rc == 0 {
      local ptpreq 0
      local ptprq : rowfullnames e(wdidmainresults)
      foreach ptpty in att att_it ame ame_it {
        if `: list posof "main:`ptpty'" in ptprq' > 0 local ++ptpreq
      }
    }
    if e(roth_ok) == 1 & `ptpreq' > 0 {
      dis as text "{p 0 4 2}Caution: pretrendtest() was skipped for want of event study coefficients with valid variance-covariance matrix information.{p_end}"
      dis as result " "
    }
    exit
  }
  * the joint test is an F on the residual df when the regression has any (e.g. poisson posts
  * none), a chi2 otherwise - the reference wooldid_ptp computed the p-value under
  local dfr = e(df_r)
  local ptpdfok 0
  if "`dfr'" != "" & "`dfr'" != "." {
    if real("`dfr'") > 0 & real("`dfr'") < . local ptpdfok 1
  }
  local ptplvl = cond(e(level) < ., strofreal(e(level)), "95")
  local ptpq 0
  foreach ptpty in att att_it ame ame_it {
    cap confirm matrix e(roth_power_`ptpty')
    if _rc != 0 continue
    * the family as the rest of the output names it (att, att_it, ame, ame_it)
    local ptplab `ptpty'
    local ptpk = e(roth_npre_`ptpty')
    local ptpkeff = e(roth_keff_`ptpty')
    * two blank lines between family blocks
    local ++ptpq
    dis as result " "
    if `ptpq' > 1 dis as result " "
    if `ptpn' > 1 dis as result "Pre-trend Testing Suite, `ptplab':"
    else dis as result "Pre-trend Testing Suite:"
    * the block's own caution, below its title. One known source of the deficiency is a
    * singleton-cell design: with i the unit, every treated (i, relative-period) cell is a single
    * observation carrying its own dummy, so its residual is exactly zero, and the robust and
    * cluster() sandwiches build this covariance from control-cell variation alone; two pre-period
    * horizons can then be reported as exactly proportional when their estimates are not. A
    * coarser i with unit effects through fe() removes it, and bootstrap() and randinf() do not read
    * this matrix
    if `ptpkeff' < `ptpk' dis as text "{p 0 4 2}Caution: the `ptpty' pre-period variance-covariance block is rank-deficient {bind:(rank `ptpkeff' of `ptpk')}, so the slope, its CI, the joint test and the detectable-trend columns use only `ptpkeff' of the pre-period coefficients.{p_end}"
    * no joint test on a single pre-treatment coefficient: the slope line carries it. The
    * statistic at 2 decimals and the p-value at 3, as the tables' t and p columns. The
    * statistic's format is wide, so a large value keeps its 2 decimals rather than turning to
    * e-notation; Stata itself prints values from about 1e23 in e-notation at any width
    if `ptpk' > 1 {
      local ptpjt = strtrim(string(e(roth_prep_`ptpty'), "%8.3f"))
      if `ptpdfok' local ptpjt F(`ptpkeff', `dfr') = `=strtrim(string(e(roth_W_`ptpty')/`ptpkeff', "%32.2f"))', p = `ptpjt'
      else local ptpjt chi2(`ptpkeff') = `=strtrim(string(e(roth_W_`ptpty'), "%32.2f"))', p = `ptpjt'
      dis as result "{p 0 4 2}Joint test of pre-treatment relative period coefficients: {bind:`ptpjt'}{p_end}"
    }
    local ptpsl = strtrim(string(e(roth_slope_`ptpty'), "%9.0g"))
    local ptpse = strtrim(string(e(roth_slope_se_`ptpty'), "%9.0g"))
    local ptpll = strtrim(string(e(roth_slope_ll_`ptpty'), "%9.0g"))
    local ptpul = strtrim(string(e(roth_slope_ul_`ptpty'), "%9.0g"))
    dis as result "{p 0 4 2}Pre-trend slope fit on pre-treatment coefficients: {bind:`ptpsl' (`ptpse'); `ptplvl'% CI `ptpll' to `ptpul'}{p_end}"
    * the size of the any-pre-period-individually-significant pre-test: by exact quadrature up to
    * 4 pre-treatment coefficients, by quasi-Monte Carlo above, where a computed value is marked
    * (simulated). A size, not a p-value, so it keeps 4 decimals
    local ptpsim
    if "`e(roth_nissize_`ptpty')'" != "" {
      local ptpnis = strtrim(string(e(roth_nissize_`ptpty'), "%6.4f"))
      if `ptpk' > 4 local ptpsim " (simulated)"
    }
    else local ptpnis not computed
    dis as result "{p 0 4 2}Probability`ptpsim' that a pre-treatment coefficient is statistically significant given no pre-trend: {bind:`ptpnis'}{p_end}"
    * the bias columns are conditional on passing the pre-test where e(roth_ubias_*) holds the
    * unconditional ones; a stored result without it has the unconditional columns and the old lead-in
    cap confirm matrix e(roth_ubias_`ptpty')
    if _rc == 0 dis as result "{p 0 4 2}Minimum detectable trends by power level and implied biases in post-treatment `ptplab', given the pre-test is passed:{p_end}"
    else dis as result "{p 0 4 2}Minimum detectable trends by power level and implied biases in post-treatment `ptplab':{p_end}"
    * %10.4g keeps the five columns in one 74-column panel
    matlist e(roth_power_`ptpty'), format(%10.4g)
    * the reason a size or mdt_indiv is missing, recorded by wooldid_ptp
    if "`e(wdid_ptpwhy_`ptpty')'" == "acc" dis as text "{p 0 4 2}Not computed: poor simulation accuracy (above 1e-4).{p_end}"
    if "`e(wdid_ptpwhy_`ptpty')'" == "sing" dis as text "{p 0 4 2}Not computed: singular pre-treatment covariance matrix.{p_end}"
    * a bias column missing for want of the covariance of the pre-treatment coefficients with the
    * pooled estimate (e(wdid_ptpvsrc_<family>) none) where its unconditional value exists
    if "`e(wdid_ptpvsrc_`ptpty')'" == "none" {
      local ptpnov 0
      cap confirm matrix e(roth_ubias_`ptpty')
      if _rc == 0 {
        tempname ptpU ptpP
        matrix `ptpU' = e(roth_ubias_`ptpty')
        matrix `ptpP' = e(roth_power_`ptpty')
        forval ptpr = 1/`=rowsof(`ptpU')' {
          if !missing(`ptpU'[`ptpr', 1]) & missing(`ptpP'[`ptpr', 4]) local ptpnov 1
          if !missing(`ptpU'[`ptpr', 2]) & missing(`ptpP'[`ptpr', 5]) local ptpnov 1
        }
      }
      if `ptpnov' dis as text "{p 0 4 2}Not computed: covariance of the pre-treatment coefficients with the `ptplab' unavailable.{p_end}"
    }
    * the likelihood ratios and Bayes factors at the detectable trends, with what each is
    cap confirm matrix e(roth_evid_`ptpty')
    if _rc == 0 {
      dis as result " "
      dis as result "{p 0 4 2}Likelihood ratios and Bayes factors at those trends:{p_end}"
      matlist e(roth_evid_`ptpty'), format(%12.4g)
      dis as text "{p 0 4 2}Likelihood ratio: likelihood of the pre-treatment coefficients under the trend, relative to no trend.{p_end}"
      dis as text "{p 0 4 2}Bayes factor: P(pass | trend) / P(pass | no trend), where pass means the pre-test does not reject.{p_end}"
    }
    * the expected event study after passing: relyr, the estimate, and each level's trend and
    * expected path (the lb and ub columns stay in e())
    cap confirm matrix e(roth_path_`ptpty')
    if _rc == 0 {
      tempname ptpX ptpY
      matrix `ptpX' = e(roth_path_`ptpty')
      matrix `ptpY' = `ptpX'[1..., 1..2]
      if colsof(`ptpX') > 4 matrix `ptpY' = `ptpY', `ptpX'[1..., 5...]
      dis as result " "
      dis as result "{p 0 4 2}Expected event study after passing the individual-coefficient pre-test, at each mdt_indiv trend:{p_end}"
      matlist `ptpY', format(%9.4g)
    }
  }
  dis as result " "
end

*** mata for wooldid_ptp's NIS columns above four pre-treatment coefficients, where the exact
*** quadrature (mvnormalcvqp) is too slow: Genz's quasi-Monte Carlo rectangle probabilities and
*** the detectable-trend root on them. The cap mata drop makes the file re-loadable in a session
cap mata: mata drop wooldid_ptpprime()
cap mata: mata drop wooldid_ptpcbc()
cap mata: mata drop wooldid_ptpsv()
cap mata: mata drop wooldid_ptproot()
cap mata: mata drop wooldid_ptpqmc()
cap mata: mata drop wooldid_ptpsvm()
cap mata: mata drop wooldid_ptptal()
cap mata: mata drop wooldid_ptplsh()
cap mata: mata drop wooldid_ptpfull()
cap mata: mata drop wooldid_ptpcvj()
cap mata: mata drop wooldid_ptpcvv()
cap mata: mata drop wooldid_ptpcvp()
cap mata: mata drop wooldid_ptpcb()
cap mata: mata drop wooldid_ptppath()
mata:
// the largest prime not above n (n >= 3), by trial division
real scalar wooldid_ptpprime(real scalar n)
{
  real scalar p, f, ok
  for (p = floor(n); p > 2; p--) {
    ok = 1
    for (f = 2; f*f <= p; f++) {
      if (mod(p, f) == 0) {
        ok = 0
        break
      }
    }
    if (ok) return(p)
  }
  return(2)
}

// the generating vector (1 x d integers, the first 1) of a rank-1 lattice rule on p points, p an
// odd prime, built component by component to minimize the worst-case error in the weighted
// Korobov space of smoothness 1 (kernel the Bernoulli polynomial B2, product weights 1, 1, .8,
// .8^2, ...), by the fast construction of Nuyens and Cools (2006): with the candidates taken as
// the powers of a primitive root, each component's search is one circular convolution. The
// construction of scipy.stats' _cbc_lattice except in how a component is picked among near-equal
// candidates (below): the vectors agree with scipy's at 4,093 points (9 components checked) and
// 8,191 points (14), and differ at 65,521 points from the second component on. The first d
// components do not depend on how many follow
real rowvector wooldid_ptpcbc(real scalar d, real scalar p)
{
  real scalar m, g, f, j, e, r, ok, s, w, x, nf
  real colvector pm, c, q, rc, lin, cv, fs, ix, ix2
  complex colvector fc
  real matrix wt
  real rowvector z
  m = (p - 1)/2
  // the prime factors of p - 1, then the smallest primitive root g: g^((p-1)/f) != 1 for each
  // factor f, by repeated squaring (every product stays below p^2 < 2^53)
  fs = J(0, 1, .)
  x = p - 1
  for (f = 2; f*f <= x; f++) {
    if (mod(x, f) == 0) {
      fs = fs \ f
      while (mod(x, f) == 0) x = x/f
    }
  }
  if (x > 1) fs = fs \ x
  for (g = 2; g < p; g++) {
    ok = 1
    for (j = 1; j <= rows(fs); j++) {
      e = (p - 1)/fs[j]
      r = 1
      x = g
      while (e > 0) {
        if (mod(e, 2) == 1) r = mod(r*x, p)
        x = mod(x*x, p)
        e = floor(e/2)
      }
      if (r == 1) {
        ok = 0
        break
      }
    }
    if (ok) break
  }
  pm = J(m, 1, 1)
  for (j = 2; j <= m; j++) pm[j] = mod(g*pm[j-1], p)
  pm = rowmin((pm, p :- pm))
  c = (pm/p):^2 - pm/p :+ 1/6
  nf = 2^ceil(ln(2*m)/ln(2))
  fc = fft(c \ J(nf - m, 1, 0))
  z = J(1, d, 1)
  q = J(m, 1, 1)
  w = 0
  for (s = 2; s <= d; s++) {
    // rc[t] = c[(w - t) mod m], t = 0..m-1: the kernel at the chosen candidate, in group order
    rc = c[mod((w + m) :- (0::m-1), m) :+ 1]
    q = q :* (1 :+ (s <= 3 ? 1 : .8^(s - 3)) :* rc)
    // circular convolution of c and q, folded from the linear one (fft() takes powers of 2 only)
    lin = Re(invfft(fc :* fft(q \ J(nf - m, 1, 0))))
    cv = lin[1..m] + (lin[m+1..2*m-1] \ 0)
    // the candidates whose criterion lies within 1e-9 times the largest |cv| of the minimum, and
    // the smallest of them is taken. The window is scaled by the worst candidate, not by the
    // minimum, so it holds the exact ties (z and -1/z mod p, when two components carry the same
    // weight) and, on the larger lattices, near-minimal candidates as well: at 65,521 points it
    // spans about 2% of the minimum, and the candidate taken is then not always the minimiser.
    // Any generating vector gives an unbiased estimate under the random shifts, and the error
    // estimate measures the rule actually used
    ix = selectindex(cv :<= min(cv) + 1e-9*max(abs(cv)))
    minindex(pm[ix], 1, ix2, wt)
    w = ix[ix2[1]] - 1
    z[s] = pm[w + 1]
  }
  return(z)
}

// Genz's (1992) separation-of-variables estimate of P(lo <= X <= hi), X ~ N(0, L*L'), L lower
// triangular with the variables in integration order. Passed scaled: A = L with each row divided
// by its diagonal element, lo and hi (k x 1) divided by the same. Integration points: the lattice
// Xb (k-1 x p, one point per column) shifted by each row of U (M x k-1) and folded by the tent
// transform x -> |2x - 1|. Returns the mean over the points of each shift (M x 1). A point whose
// interval has no width carries a zero factor, and the value it draws there (invnormal() of 0 or
// 1, missing) is set to 0 so the missing does not reach later factors
real colvector wooldid_ptpsv(real matrix A, real colvector lo, real colvector hi,
                             real matrix Xb, real matrix U)
{
  real scalar k, M, r, i, p
  real colvector tot
  real rowvector s, d, de, f
  real matrix X, Y
  k = rows(A)
  M = rows(U)
  p = cols(Xb)
  tot = J(M, 1, 0)
  Y = J(k - 1, p, 0)
  for (r = 1; r <= M; r++) {
    X = Xb :+ U[r, .]'
    X = abs(2*(X - (X :>= 1)) :- 1)
    d = normal(lo[1])
    f = normal(hi[1]) - d
    Y[1, .] = editmissing(invnormal(d :+ X[1, .]:*f), 0)
    for (i = 2; i <= k; i++) {
      s = A[i, 1..i-1]*Y[1..i-1, .]
      d = normal(lo[i] :- s)
      de = normal(hi[i] :- s) - d
      f = f:*de
      if (i < k) Y[i, .] = editmissing(invnormal(d + X[i, .]:*de), 0)
    }
    tot[r] = sum(f)/p
  }
  return(tot)
}

// wooldid_ptpsv's estimate with the first moment: for each shift (row), the probability P(lo <= X <=
// hi) and E[Y 1{lo <= X <= hi}] (k columns), X = L*Y, Y standard normal, on the same points and
// scaling. The first k-1 coordinates are the drawn values weighted by the point's probability; the
// last is never drawn, and its term is integrated in closed form: the density at the lower limit
// minus the density at the upper, times the probability of the first k-1 intervals. Returns M x (1 + k)
real matrix wooldid_ptpsvm(real matrix A, real colvector lo, real colvector hi,
                           real matrix Xb, real matrix U)
{
  real scalar k, M, r, i, p
  real matrix out, X, Y
  real rowvector s, d, de, f, gk
  k = rows(A)
  M = rows(U)
  p = cols(Xb)
  out = J(M, 1 + k, 0)
  Y = J(k - 1, p, 0)
  for (r = 1; r <= M; r++) {
    X = Xb :+ U[r, .]'
    X = abs(2*(X - (X :>= 1)) :- 1)
    d = normal(lo[1])
    f = normal(hi[1]) - d
    Y[1, .] = editmissing(invnormal(d :+ X[1, .]:*f), 0)
    for (i = 2; i <= k; i++) {
      s = A[i, 1..i-1]*Y[1..i-1, .]
      d = normal(lo[i] :- s)
      de = normal(hi[i] :- s) - d
      if (i == k) gk = f:*(normalden(lo[i] :- s) - normalden(hi[i] :- s))
      f = f:*de
      if (i < k) Y[i, .] = editmissing(invnormal(d + X[i, .]:*de), 0)
    }
    out[r, 1] = sum(f)/p
    out[r, 2..k] = (Y*f')'/p
    out[r, 1 + k] = sum(gk)/p
  }
  return(out)
}

// P(lo <= b <= hi) and E[b | lo <= b <= hi] for b ~ N(mu, S), up to four coordinates, exactly, by
// Tallis' (1961) formula: E[b - mu | box] = S*q/P, where q_i is F_i(lo_i) - F_i(hi_i) and F_i(x)
// the normal density of b_i at x times the probability that the other coordinates lie in their
// box given b_i = x. P by mvnormalcvqp on 1000 points, the evaluation the mdt_indiv bisection
// uses; the conditional probabilities on k - 1 coordinates on 100 points (normal() and binormal()
// below three coordinates, where the count is irrelevant): on three coordinates 100 points agree
// with 1000 and 3000 to 2e-11 on strongly correlated blocks, and 1000 would cost .05 s a call.
// Returns (P, E[b | box]), 1 x (1 + k)
real rowvector wooldid_ptptal(real matrix S, real rowvector mu, real rowvector lo, real rowvector hi)
{
  real scalar k, P, i, s
  real rowvector q, o, b
  real matrix cS
  k = cols(mu)
  P = mvnormalcvqp(lo, hi, mu, vech(S)', 1000)
  q = J(1, k, 0)
  for (i = 1; i <= k; i++) {
    s = sqrt(S[i, i])
    if (k == 1) q[i] = normalden(lo[i], mu[i], s) - normalden(hi[i], mu[i], s)
    else {
      o = select(1..k, (1..k) :!= i)
      cS = S[o, o] - S[o, i]*S[i, o]/S[i, i]
      cS = (cS + cS')/2
      b = S[o, i]'/S[i, i]
      q[i] = normalden(lo[i], mu[i], s)*mvnormalcvqp(lo[o], hi[o], mu[o] + b*(lo[i] - mu[i]), vech(cS)', 100) - normalden(hi[i], mu[i], s)*mvnormalcvqp(lo[o], hi[o], mu[o] + b*(hi[i] - mu[i]), vech(cS)', 100)
    }
  }
  return((P, mu + (S*q')'/P))
}

// the weight shares of the rows touse marks, by the value of relv: (value, share) for each value
// whose rows carry nonzero weight, in ascending order, written to the Stata matrix outname. The
// values are relative periods, so integers; nothing is written when one is not, when there are no
// rows, or when the weights do not sum to a positive number. Nothing is sorted: Mata's sort()
// would move Stata's sort random-number state
void wooldid_ptplsh(string scalar relv, string scalar wv, string scalar touse, string scalar outname)
{
  real matrix X, L
  real scalar v, mn, mx, s, tot
  X = st_data(., (relv, wv), touse)
  if (rows(X) == 0) return
  if (hasmissing(X)) return
  if (sum(X[., 1] :!= round(X[., 1])) > 0) return
  mn = min(X[., 1])
  mx = max(X[., 1])
  if (mx - mn > 10000) return
  L = J(0, 2, .)
  for (v = mn; v <= mx; v++) {
    s = quadsum(X[., 2]:*(X[., 1] :== v))
    if (s != 0) L = L \ (v, s)
  }
  tot = quadsum(L[., 2])
  if (rows(L) == 0 | tot <= 0 | tot >= .) return
  L[., 2] = L[., 2]/tot
  st_matrix(outname, L)
}

// Cov(b_pre, the pooled estimate) = V[pre, post]*l when the event study's post coefficients cover
// every relative period in L (relative period, weight share), l the shares placed on the post
// coefficients: written to the Stata matrix outname (k x 1) only when l'b_post and sqrt(l'V l)
// reproduce the reported estimate and standard error in es (1 x 2) to 1e-8 of the standard error,
// so that the pooled estimate is that combination of the event-study coefficients
void wooldid_ptpfull(real rowvector b, real matrix V, string rowvector lb, real matrix L,
                     real rowvector es, string scalar outname)
{
  real rowvector pre, post, relp, j
  real colvector l
  real scalar i, a, s
  pre = selectindex(substr(lb, 1, 3) :== "pre")
  post = selectindex(substr(lb, 1, 4) :== "post")
  if (cols(pre) == 0 | cols(post) == 0 | rows(L) == 0) return
  if (es[1] >= . | es[2] >= . | es[2] <= 0) return
  relp = strtoreal(substr(lb[post], 5, .))
  l = J(cols(post), 1, 0)
  for (i = 1; i <= rows(L); i++) {
    j = selectindex(relp :== L[i, 1])
    if (cols(j) != 1) return
    l[j] = L[i, 2]
  }
  a = b[post]*l
  s = sqrt(l'*V[post, post]*l)
  if (abs(a - es[1]) > 1e-8*es[2] | abs(s - es[2]) > 1e-8*es[2]) return
  st_matrix(outname, V[pre, post]*l)
}

// wooldid_ptpcv m(j): row r of the last margins call's Jacobian, with that row's estimate and
// variance, to the Stata matrix jn as (J, b, var), when J*e(V)*J' reproduces r(V)[r, r] to 1e-8 of it
void wooldid_ptpcvj(real scalar r, string scalar jn)
{
  real matrix J, V, RV
  real rowvector b
  real scalar s
  J = st_matrix("r(Jacobian)")
  RV = st_matrix("r(V)")
  b = st_matrix("r(b)")
  V = st_matrix("e(V)")
  if (rows(J) < r | cols(J) != cols(V) | rows(V) != cols(V) | rows(RV) < r | cols(b) < r) return
  J = J[r, .]
  if (hasmissing(J) | hasmissing(V)) return
  s = J*V*J'
  if (!(RV[r, r] > 0 & RV[r, r] < .) | abs(s - RV[r, r]) > 1e-8*RV[r, r]) return
  st_matrix(jn, (J, b[r], RV[r, r]))
}

// wooldid_ptpcv m(v): the last margins call's event-study estimates, columns f on, labelled lb
// (pre<h>/post<h>), against the pooled estimate's row jn from m(j). Writes to the Stata matrix cn,
// for the k pre-treatment coefficients, a (k + 2) x (k + 1) matrix: row 1 their covariances with the
// pooled estimate, then its variance; row 2 the coefficients, then the estimate; rows 3.. their
// covariance block; all under e(V), columns named by the labels and _pool. Only when
// J_es*e(V)*J_es' reproduces r(V) over the event-study columns to 1e-8 on the correlation scale
void wooldid_ptpcvv(string scalar jn, real scalar f, string rowvector lb, string scalar cn)
{
  real matrix JA, J, V, RV, S, C
  real rowvector b, pre
  real colvector d
  real scalar n, p, k
  JA = st_matrix(jn)
  J = st_matrix("r(Jacobian)")
  RV = st_matrix("r(V)")
  b = st_matrix("r(b)")
  V = st_matrix("e(V)")
  n = cols(b) - f + 1
  p = cols(V)
  if (f < 1 | n < 1 | n != cols(lb) | rows(J) != cols(b) | cols(J) != p | rows(V) != p) return
  if (rows(JA) != 1 | cols(JA) != p + 2 | rows(RV) != cols(b) | cols(RV) != cols(b)) return
  pre = selectindex(substr(lb, 1, 3) :== "pre")
  k = cols(pre)
  if (k == 0) return
  J = J[f..cols(b), .]
  RV = RV[f..cols(b), f..cols(b)]
  if (hasmissing(J) | hasmissing(RV) | hasmissing(V) | hasmissing(JA)) return
  S = J*V*J'
  d = sqrt(abs(diagonal(RV)))
  if (any(abs(S - RV) :> 1e-8*(d*d'))) return
  C = ((J[pre, .]*V*JA[1, 1..p]')', JA[1, p + 2]) \ (b[f - 1 :+ pre], JA[1, p + 1]) \ (S[pre, pre], J(k, 1, .))
  st_matrix(cn, C)
  st_matrixcolstripe(cn, (J(k + 1, 1, ""), (lb[pre], "_pool")'))
}

// wooldid_ptpcv m(post): from cn (m(v)), the 1 x k covariances under the pre-treatment labels, to the
// Stata matrix outn, when the kept coefficients and covariance block equal the posted event study's
// (bes, Ves, labels lbes) at those labels, to 1e-8 of the standard errors and on the correlation
// scale, and the kept estimate and variance reproduce es (estimate, se) to 1e-8 of the se
void wooldid_ptpcvp(string scalar cn, real rowvector bes, real matrix Ves, string rowvector lbes,
                    real rowvector es, string scalar outn)
{
  real matrix C
  string rowvector cs
  real rowvector idx, w, sd
  real scalar k, i
  C = st_matrix(cn)
  cs = st_matrixcolstripe(cn)[., 2]'
  k = cols(C) - 1
  if (k < 1 | rows(C) != k + 2 | cs[k + 1] != "_pool") return
  if (cols(bes) != cols(lbes) | rows(Ves) != cols(lbes) | cols(Ves) != cols(lbes)) return
  idx = J(1, k, .)
  for (i = 1; i <= k; i++) {
    w = selectindex(lbes :== cs[i])
    if (cols(w) != 1) return
    idx[i] = w
  }
  sd = sqrt(diagonal(Ves[idx, idx]))'
  if (hasmissing(sd) | hasmissing(bes[idx]) | hasmissing(C[1..2, .])) return
  if (any(abs(C[2, 1..k] - bes[idx]) :> 1e-8*sd)) return
  if (any(abs(C[3..k + 2, 1..k] - Ves[idx, idx]) :> 1e-8*(sd'*sd))) return
  if (es[1] >= . | es[2] >= . | es[2] <= 0 | !(C[1, k + 1] > 0)) return
  if (abs(C[2, k + 1] - es[1]) > 1e-8*es[2] | abs(sqrt(C[1, k + 1]) - es[2]) > 1e-8*es[2]) return
  st_matrix(outn, C[1, 1..k])
  st_matrixcolstripe(outn, (J(k, 1, ""), cs[1..k]'))
}

// the two bias columns conditional on passing the pre-test, one row per level, to the Stata matrix
// outname (bias_joint bias_indiv). P: e(roth_power_*) (mdt_joint, mdt_indiv in columns 2 and 3);
// UB: the unconditional g*(hbar - ref) of both; MO: P(pass) and E[b_pre | pass] at mdt_indiv; MJ:
// R at mdt_joint; v (the Stata matrix named vn, empty when unavailable); Si: S^-1, the generalized
// inverse on a rank-deficient block; m the trend. Individual test (Roth 2022, Prop. 1):
// g*(hbar - ref) + v'Si*(E[b_pre | pass] - g*m), 0 at g = 0 for any v. Joint test, where
// E[b_pre | pass] = g*m*R: g*(hbar - ref) + g*(R - 1)*v'Si*m. Missing where an input is
void wooldid_ptpcb(real matrix P, real matrix UB, real matrix MO, real matrix MJ, string scalar vn,
                   real matrix Si, real colvector m, string scalar outname)
{
  real matrix CB
  real colvector v
  real scalar l, k, hv
  k = rows(m)
  hv = (vn != "")
  if (hv) v = st_matrix(vn)
  CB = J(rows(P), 2, .)
  for (l = 1; l <= rows(P); l++) {
    if (hv & UB[l, 1] < . & MJ[l, 1] < .) CB[l, 1] = UB[l, 1] + P[l, 2]*(MJ[l, 1] - 1)*(v'*Si*m)
    if (UB[l, 2] < .) {
      if (P[l, 3] == 0) CB[l, 2] = 0
      else if (hv & !hasmissing(MO[l, 2..1+k])) CB[l, 2] = UB[l, 2] + v'*Si*(MO[l, 2..1+k]' - P[l, 3]*m)
    }
  }
  st_matrix(outname, CB)
}

// the expected event study after passing the individual-coefficient pre-test (pretrends'
// meanAfterPretesting), to the Stata matrix outname. Rows: the event-study coefficients (b, labels
// lb) in their order, with the reference period's row (all zeros but its relative period) placed
// before the first coefficient above it. Columns: relyr, estimate, lb, ub (CI, 2 x cols(b)), then
// for each level in levs the trend at its mdt_indiv g, g*(relyr - ref) on every row, and the
// expected coefficient among the draws that pass under a true path equal to that trend and no
// effect, g*m_j + V[j, pre]*S^-1*(E[b_pre | pass] - g*m_pre) (Roth 2022, Prop. 1), a pre row being
// its own truncated mean E[b_j | pass] (MO: P and E[b_pre | pass] by level). Missing where g, or
// the truncated mean, is
void wooldid_ptppath(real rowvector b, real matrix V, string rowvector lb, real scalar ref,
                     real matrix CI, real colvector g, real matrix MO, real matrix Si,
                     string scalar outname, string scalar levs)
{
  real rowvector rel, pre
  real colvector rr, m, d, a
  real matrix O
  real scalar K, k, n, l, j, ir, c
  string rowvector lv, rn, cn
  K = cols(b)
  rel = J(1, K, .)
  for (j = 1; j <= K; j++) {
    if (substr(lb[j], 1, 3) == "pre") rel[j] = -strtoreal(substr(lb[j], 4, .))
    else rel[j] = strtoreal(substr(lb[j], 5, .))
  }
  pre = selectindex(substr(lb, 1, 3) :== "pre")
  k = cols(pre)
  lv = tokens(levs)
  ir = K + 1
  for (j = K; j >= 1; j--) {
    if (rel[j] > ref) ir = j
  }
  n = K + 1
  O = J(n, 4 + 2*cols(lv), .)
  rr = (1::K) + ((1::K) :>= ir)
  O[rr, 1] = rel'
  O[rr, 2] = b'
  O[rr, 3] = CI[1, .]'
  O[rr, 4] = CI[2, .]'
  O[ir, 1..4] = (ref, 0, 0, 0)
  m = (rel :- ref)'
  for (l = 1; l <= cols(lv); l++) {
    c = 3 + 2*l
    if (g[l] >= .) continue
    O[rr, c] = g[l]*m
    O[ir, c] = 0
    if (hasmissing(MO[l, 2..1+k])) continue
    d = MO[l, 2..1+k]' - g[l]*m[pre]
    a = g[l]*m + V[., pre]*Si*d
    a[pre] = MO[l, 2..1+k]'
    O[rr, c + 1] = a
    O[ir, c + 1] = 0
  }
  st_matrix(outname, O)
  rn = J(1, n, "")
  rn[rr'] = lb
  // the reference row's name and the column names
  rn[ir] = (ref < 0 ? "pre" + strofreal(-ref) : "post" + strofreal(ref))
  cn = ("relyr", "estimate", "lb", "ub")
  for (l = 1; l <= cols(lv); l++) cn = (cn, "trend_p" + lv[l], "after_p" + lv[l])
  st_matrixrowstripe(outname, (J(n, 1, ""), rn'))
  st_matrixcolstripe(outname, (J(cols(cn), 1, ""), cn'))
}

// the trend gamma >= 0 at which the rejection rate 1 - P(lo0 - gamma*mz <= X <= hi0 - gamma*mz)
// reaches t, every rate taken on the same points, given the rate size < t (error estimate esize) at
// gamma = 0. Without a positive g0 the bracket is the quadrature path's (from 8*se, doubled before
// each evaluation); with one (a root found on fewer points) it is searched outward from g0 in steps
// doubling from g0/1000. Then Brent's method. Returns (gamma, rate at gamma, its error estimate:
// 3 standard errors of the shift means), missing when an evaluation fails or no bracket is found
real rowvector wooldid_ptproot(real matrix A, real colvector lo0, real colvector hi0, real colvector mz,
                               real matrix Xb, real matrix U, real scalar t, real scalar size,
                               real scalar esize, real scalar se, real scalar g0)
{
  real scalar M, it, a, b, c, fa, fb, fc, ea, eb, ec, dd, ee, tol1, xm, s, pp, qq, rr, h
  real colvector v
  M = rows(U)
  a = 0
  fa = size - t
  ea = esize
  if (g0 >= . | g0 <= 0) {
    b = 8*se
    fb = -1
    it = 0
    while (fb < 0 & it < 60) {
      b = 2*b
      v = wooldid_ptpsv(A, lo0 - b*mz, hi0 - b*mz, Xb, U)
      fb = 1 - mean(v) - t
      if (fb >= .) return((., ., .))
      eb = 3*sqrt(variance(v)/M)
      it++
    }
    if (fb < 0) return((., ., .))
  }
  else {
    h = 1e-3*g0
    b = g0
    v = wooldid_ptpsv(A, lo0 - b*mz, hi0 - b*mz, Xb, U)
    fb = 1 - mean(v) - t
    if (fb >= .) return((., ., .))
    eb = 3*sqrt(variance(v)/M)
    it = 0
    if (fb < 0) {
      // the root lies above g0: step the upper end up, the last point below becoming the lower
      while (fb < 0) {
        if (++it > 60) return((., ., .))
        a = b
        fa = fb
        ea = eb
        b = b + h
        h = 2*h
        v = wooldid_ptpsv(A, lo0 - b*mz, hi0 - b*mz, Xb, U)
        fb = 1 - mean(v) - t
        if (fb >= .) return((., ., .))
        eb = 3*sqrt(variance(v)/M)
      }
    }
    else {
      // the root lies at or below g0: step the lower end down, to 0 at the lowest, where the
      // rate is the size
      a = b
      fa = fb
      ea = eb
      while (fa >= 0) {
        if (++it > 60) return((., ., .))
        b = a
        fb = fa
        eb = ea
        a = a - h
        h = 2*h
        if (a <= 0) {
          a = 0
          fa = size - t
          ea = esize
          break
        }
        v = wooldid_ptpsv(A, lo0 - a*mz, hi0 - a*mz, Xb, U)
        fa = 1 - mean(v) - t
        if (fa >= .) return((., ., .))
        ea = 3*sqrt(variance(v)/M)
      }
    }
  }
  c = b
  fc = fb
  ec = eb
  dd = b - a
  ee = dd
  for (it = 1; it <= 100; it++) {
    if ((fb > 0 & fc > 0) | (fb < 0 & fc < 0)) {
      c = a
      fc = fa
      ec = ea
      dd = b - a
      ee = dd
    }
    if (abs(fc) < abs(fb)) {
      a = b
      b = c
      c = a
      fa = fb
      fb = fc
      fc = fa
      ea = eb
      eb = ec
      ec = ea
    }
    tol1 = 2*epsilon(1)*abs(b) + 0.5e-8*se
    xm = 0.5*(c - b)
    if (abs(xm) <= tol1 | fb == 0) break
    if (abs(ee) >= tol1 & abs(fa) > abs(fb)) {
      s = fb/fa
      if (a == c) {
        pp = 2*xm*s
        qq = 1 - s
      }
      else {
        qq = fa/fc
        rr = fb/fc
        pp = s*(2*xm*qq*(qq - rr) - (b - a)*(rr - 1))
        qq = (qq - 1)*(rr - 1)*(s - 1)
      }
      if (pp > 0) qq = -qq
      pp = abs(pp)
      if (2*pp < min((3*xm*qq - abs(tol1*qq), abs(ee*qq)))) {
        ee = dd
        dd = pp/qq
      }
      else {
        dd = xm
        ee = dd
      }
    }
    else {
      dd = xm
      ee = dd
    }
    a = b
    fa = fb
    ea = eb
    if (abs(dd) > tol1) b = b + dd
    else b = b + (xm >= 0 ? tol1 : -tol1)
    v = wooldid_ptpsv(A, lo0 - b*mz, hi0 - b*mz, Xb, U)
    fb = 1 - mean(v) - t
    if (fb >= .) return((., ., .))
    eb = 3*sqrt(variance(v)/M)
  }
  return((b, fb + t, eb))
}

// pretrendtest()'s NIS diagnostics above four pre-treatment coefficients: b ~ N(gamma*m, S), the
// pre-test rejecting when any |b_j| > crit*sd_j. Returns (size, then the mdt for each power level
// in tg, in percent): the size is the rejection rate at gamma = 0, each mdt the gamma >= 0 at which
// the rate reaches that level (0 where the size already does), missing where a value is not
// computed. The rates are Genz's quasi-Monte Carlo estimates (wooldid_ptpsv). The variables are
// standardized and ordered once, by pivoted Cholesky on the correlation matrix taking the largest
// remaining conditional variance first (the Genz-Bretz rule at gamma = 0, where every
// standardized limit is +-crit), and every rate of one root is taken on the same points, so it is
// a smooth function of gamma. The points are a rank-1 lattice (wooldid_ptpcbc) on p points, p the
// largest prime below 2^12, 2^13, ..., 2^16, shifted by 10 fixed pseudo-random vectors from a
// seeded MINSTD generator: deterministic, and Stata's random-number generator is not touched. The
// error estimate is 3 standard errors of the 10 shift means. The size is taken on the first
// lattice whose estimate is at most 2.5e-5, each mdt likewise starting from the size's lattice,
// and a value whose estimate still exceeds 1e-4 on the largest is not computed. An mdt depends
// only on its own level, so it does not move with the other levels requested. A singular S is
// not computed, as the quadrature path leaves it. The caller's local ptpqwhy says why a value is
// missing: sing (a conditional variance at or below 1e-10: S is singular) or acc (an estimate
// above 1e-4), and stays empty otherwise.
// Given momname, it also writes that Stata matrix, one row per level: P(pass) at the level's mdt,
// its error estimate, E[b | pass] (k values, in the order of S) and their error estimates, all
// missing where the mdt is. At an mdt of 0 they are 1 - size and 0. Otherwise they come from a
// separate pass after every root is found (so no mdt moves), at the mdt, on the lattice the root
// was found on, and on the larger lattices in turn while an error estimate of E[b | pass], in
// standard deviations of that coefficient, exceeds 1e-4. The error estimate is 3 standard errors
// of the ratio estimate across the shifts. Where the largest lattice still exceeds 1e-4, E[b |
// pass] is not computed and ptpqwhy is acc
real rowvector wooldid_ptpqmc(real matrix S, real colvector m, real scalar crit, real scalar se,
                              real rowvector tg, | string scalar momname)
{
  real scalar k, M, j, i, im, x, js, l, t, nj, g, Pm
  real colvector sd, cv, mz, lo0, hi0, v, dg, o
  real matrix R, Lr, A, U, MOM, W, D, Q
  real rowvector out, z, P0, E0, rt, rg, jr, Zm, ez
  pointer(real matrix) rowvector XP
  k = rows(S)
  M = 10
  nj = 5
  out = J(1, 1 + cols(tg), .)
  st_local("ptpqwhy", "")
  if (args() == 6) {
    if (momname != "") st_matrix(momname, J(cols(tg), 2 + 2*k, .))
  }
  sd = sqrt(diagonal(S))
  if (hasmissing(sd)) return(out)
  if (min(sd) <= 0) return(out)
  R = S :/ (sd*sd')
  _diag(R, 1)
  o = (1::k)
  Lr = J(k, k, 0)
  for (j = 1; j <= k; j++) {
    cv = diagonal(R)[j..k]
    if (j > 1) cv = cv - rowsum(Lr[j..k, 1..j-1]:^2)
    // conditional variances within rounding of the largest tie (all of them at the first step), and
    // the first of them is taken, so the order does not turn on rounding
    i = selectindex(cv :>= max(cv) - 1e-12)[1]
    if (cv[i] >= . | cv[i] <= 1e-10) {
      st_local("ptpqwhy", "sing")
      return(out)
    }
    im = j + i - 1
    if (im != j) {
      o[(j, im)] = o[(im, j)]
      R[(j, im), .] = R[(im, j), .]
      R[., (j, im)] = R[., (im, j)]
      if (j > 1) Lr[(j, im), 1..j-1] = Lr[(im, j), 1..j-1]
    }
    Lr[j, j] = sqrt(cv[i])
    if (j < k) {
      if (j > 1) Lr[j+1..k, j] = (R[j+1..k, j] - Lr[j+1..k, 1..j-1]*Lr[j, 1..j-1]')/Lr[j, j]
      else Lr[j+1..k, j] = R[j+1..k, j]/Lr[j, j]
    }
  }
  dg = diagonal(Lr)
  A = Lr :/ dg
  mz = (m[o] :/ sd[o]) :/ dg
  lo0 = J(k, 1, -crit) :/ dg
  hi0 = J(k, 1, crit) :/ dg
  U = J(M, k - 1, .)
  x = 20260907
  for (i = 1; i <= M; i++) {
    for (j = 1; j <= k - 1; j++) {
      x = mod(48271*x, 2147483647)
      U[i, j] = x/2147483647
    }
  }
  // the lattices, built on first use and kept for the levels; the size of each, on its points
  XP = J(1, nj, NULL)
  P0 = J(1, nj, .)
  E0 = J(1, nj, .)
  for (j = 1; j <= nj; j++) {
    x = wooldid_ptpprime(2^(11 + j))
    z = wooldid_ptpcbc(k - 1, x)
    XP[j] = &(mod(z'*(1..x), x)/x)
    v = wooldid_ptpsv(A, lo0, hi0, *XP[j], U)
    if (hasmissing(v)) return(out)
    P0[j] = 1 - mean(v)
    E0[j] = 3*sqrt(variance(v)/M)
    if (E0[j] <= 2.5e-5) break
  }
  js = min((j, nj))
  if (E0[js] > 1e-4) {
    st_local("ptpqwhy", "acc")
    return(out)
  }
  out[1] = P0[js]
  // jr: the lattice each level's root was found on
  jr = J(1, cols(tg), .)
  for (l = 1; l <= cols(tg); l++) {
    t = tg[l]/100
    if (t <= out[1]) {
      out[1 + l] = 0
      continue
    }
    // rg: the root on the largest lattice reached so far; a larger lattice starts its root from it
    rg = J(1, 3, .)
    for (j = js; j <= nj; j++) {
      if (XP[j] == NULL) {
        x = wooldid_ptpprime(2^(11 + j))
        z = wooldid_ptpcbc(k - 1, x)
        XP[j] = &(mod(z'*(1..x), x)/x)
        v = wooldid_ptpsv(A, lo0, hi0, *XP[j], U)
        if (hasmissing(v)) break
        P0[j] = 1 - mean(v)
        E0[j] = 3*sqrt(variance(v)/M)
      }
      // the reported size is below t (else the level got 0 above), so a larger lattice whose size
      // reaches t would contradict it: the root from the smaller lattice stands
      if (P0[j] >= t) break
      rt = wooldid_ptproot(A, lo0, hi0, mz, *XP[j], U, t, P0[j], E0[j], se, rg[1])
      if (hasmissing(rt)) break
      rg = rt
      jr[l] = j
      if (rg[3] <= 2.5e-5) break
    }
    if (hasmissing(rg)) continue
    if (abs(rg[2] - t) < 1e-4 & rg[3] <= 1e-4) out[1 + l] = rg[1]
    else st_local("ptpqwhy", "acc")
  }
  if (args() < 6) return(out)
  if (momname == "") return(out)
  // the moment pass. In the standardized, ordered variables Z = (b[o] - g*m[o])/sd[o] = Lr*Y, so
  // E[Z 1{pass}] = Lr*E[Y 1{pass}]; the ratio to P(pass) is taken over the shift means, and its
  // error estimate from the linearized ratio (Z_r - Zm*P_r)/P across the shifts r
  MOM = J(cols(tg), 2 + 2*k, .)
  Lr = A:*dg
  for (l = 1; l <= cols(tg); l++) {
    g = out[1 + l]
    if (g >= .) continue
    if (g == 0) {
      MOM[l, .] = (1 - out[1], E0[js], J(1, 2*k, 0))
      continue
    }
    for (j = jr[l]; j <= nj; j++) {
      if (XP[j] == NULL) {
        x = wooldid_ptpprime(2^(11 + j))
        z = wooldid_ptpcbc(k - 1, x)
        XP[j] = &(mod(z'*(1..x), x)/x)
      }
      W = wooldid_ptpsvm(A, lo0 - g*mz, hi0 - g*mz, *XP[j], U)
      if (hasmissing(W)) break
      Pm = mean(W[., 1])
      if (Pm <= 0) break
      D = W[., 2..1+k]*Lr'
      Zm = mean(D)/Pm
      Q = (D - W[., 1]*Zm)/Pm
      ez = 3*sqrt(diagonal(variance(Q))'/M)
      MOM[l, (1, 2)] = (Pm, 3*sqrt(variance(W[., 1])/M))
      if (max(ez) <= 1e-4) {
        MOM[l, 2 :+ o'] = g*m[o]' + sd[o]':*Zm
        MOM[l, (2 + k) :+ o'] = sd[o]':*ez
        break
      }
    }
    if (MOM[l, 3] >= .) st_local("ptpqwhy", "acc")
  }
  st_matrix(momname, MOM)
  return(out)
}
end


* all result presentation lives in wooldid_display, out of wooldid_worker (which is near
* stata's per-program compiled-size ceiling), reading only e() - the live estimation path and
* replay (wooldid typed alone after estimation) both call it, so their output is identical by
* construction. non-eclass on purpose: ereturn inside a non-eclass program is a hard error, so
* that program is structurally incapable of altering the posted results. part(1) = header,
* the iteffects block, summary statistics and the main table; part(2) = subgroup
* tables through the pairwise comparisons (split so the eclass wooldid_ptp call can stay in the
* caller between them); part(roth) redisplays the Roth diagnostics from e(roth_*) on replay
* without re-running the quadrature.
* wooldid_cfxstripe renames CFX matrix row stripes from margins' tempvar-embedded subnames
* (e.g. "1bn.__000ABC" - volatile every run) to stable lattice_# keys, and nulls the row
* equations. it lives outside wooldid_worker (compiled-size ceiling). the lattice level is read
* from the matrix's own row subnames - no r() capture (margins' r(by#) is not a documented
* stored result). validation guarantees nonnegative integer levels, so the generated names are
* always valid; a parse failure is loud, never silent.
* between the level and the dot the subname can carry margins' markers: b or bn on the base
* level, and o on a level margins marks omitted (1bno. on the first level, 2o. on a later
* one). the rows themselves are not changed here: wooldid_cfxone has already set every row
* that holds no estimate to missing, and keeps the row under its lattice_# key, because the
* ame and att matrices, the plot axis and the replication cell accumulators all key on the
* same row set. a plot that realizes a single lattice level comes back from margins without
* the over() stripe; wooldid_cfxone has already written that level into the row names in the
* form parsed here
cap prog drop wooldid_cfxstripe
prog def wooldid_cfxstripe
version 16.0
  args cfxm
  local rn : rowfullnames `cfxm'
  local newnames
  foreach rtok of local rn {
    local rsub `rtok'
    if strpos("`rtok'", ":") > 0 local rsub = substr("`rtok'", strpos("`rtok'", ":") + 1, .)
    if !regexm("`rsub'", "^([0-9]+)(bn|b)?(o)?\.") {
      dis as error "{p 0 4 2}Error: something about your given data/specification has uncovered a novel wooldid bug; please report it with information about your situation and the following text: wooldid could not parse the CFX matrix row name '`rtok'' into a lattice level.{p_end}"
      exit 498
    }
    local newnames `newnames' lattice_`=regexs(1)'
  }
  matrix rownames `cfxm' = `newnames'
  matrix roweq `cfxm' = _
end

* wooldid_cfxone runs in the worker's two plot loops once a plot's ATT and dose matrices are
* built, before the dose figure is drawn, on the observed run and inside every bootstrap and
* randinf replication. it does three things.
* 1. when the plot's subpopulation realizes a single lattice level, margins drops the over()
* stripe from both results: the ATT row comes back as 1.<target flag> (that 1 is the target
* flag's level, not the lattice level) and the dose row as <contreat>, or o.<contreat> when the
* dose effect is omitted. the level is read from the data over the subpopulation margins used
* (the estimation sample unless noesample, positive weight) and written into the row names in
* the form wooldid_cfxstripe parses (<level>.<name>, <level>o.<name>), so both matrices are
* keyed lattice_<level>. anything but exactly one level is an error, never a guess. only this
* branch runs r-class commands, so r() is held and restored around it, as a guard: a plot
* that enters it has a single level and gets no dose marginsplot, which would read the
* margins results.
* 2. every row that holds no estimate is set to missing in all its columns: a row margins
* marks omitted (the o marker, in either matrix), and a dose row whose estimate is exactly 0
* with no standard error (no se column, or a missing one). margins marks omitted levels only
* when it computes standard errors; without them (cfxplotnose, fastnose, and the bootstrap
* and randinf replications, which run without them except under ritstat) an omitted dose
* effect comes back unmarked as a structural 0. so the 0 is never posted as an estimate,
* drawn, or harvested as a replication draw.
* 3. it returns wdcfxvoid = 1 to the caller when the dose figure is not to be drawn by
* marginsplot (wooldid_cfxfig: a single level, fewer than two dose rows with an estimate, or
* at least two estimated levels beside omitted ones, which marginsplot would draw at 0 and the
* shell draws from the posted matrix instead; when no figure is drawn, the shell's call drops
* a graph of the same name left in memory by an earlier run). gph() is the file the shell
* will save that mixed figure to, given only under saveplots() without replace on an
* analytic run: an existing file is refused here, r(602), before any table prints, as a
* refused graph save in the worker is
cap prog drop wooldid_cfxone
prog def wooldid_cfxone
version 16.0
  syntax namelist(min=2 max=2) if , lat(varname) w(varname) [NOESample gph(string)]
  local wdatt : word 1 of `namelist'
  local wdame : word 2 of `namelist'
  if strpos("`: rowfullnames `wdatt''", ":") == 0 | strpos("`: rowfullnames `wdame''", ":") == 0 {
    tempname wdcfxr
    _return hold `wdcfxr'
    marksample wdtouse, novarlist
    local wdlv
    foreach m of local namelist {
      local rn : rowfullnames `m'
      if strpos("`rn'", ":") > 0 continue
      if "`wdlv'" == "" {
        qui levelsof `lat' if `wdtouse' & `w' > 0 & `w' < . `=cond("`noesample'" == "", "& e(sample)", "")', local(wdlv)
        local wdnlv : word count `wdlv'
      }
      if `wdnlv' != 1 | rowsof(`m') != 1 {
        dis as error "{p 0 4 2}Error: something about your given data/specification has uncovered a novel wooldid bug; please report it with information about your situation and the following text: wooldid found `wdnlv' lattice level(s) for a CFX matrix whose row name '`rn'' carries none.{p_end}"
        exit 498
      }
      if regexm("`rn'", "^[0-9]+(.*)$") {
        local rn = "`wdlv'" + regexs(1)
      }
      else if substr("`rn'", 1, 2) == "o." local rn `wdlv'`rn'
      else local rn `wdlv'.`rn'
      matrix rownames `m' = `rn'
    }
    _return restore `wdcfxr'
  }
  foreach m of local namelist {
    local rix 0
    foreach rtok in `: rowfullnames `m'' {
      local ++rix
      local rsub = substr("`rtok'", strpos("`rtok'", ":") + 1, .)
      if regexm("`rsub'", "^[0-9]+(bn|b)?o\.") | ("`m'" == "`wdame'" & `m'[`rix', 1] == 0 & (colsof(`m') < 2 | `m'[`rix', min(2, colsof(`m'))] >= .)) {
        matrix `m'[`rix', 1] = J(1, colsof(`m'), .)
      }
    }
  }
  wooldid_cfxfig `wdame' ame
  if `"`gph'"' != "" & `wdcfxfig' == 2 confirm new file `"`gph'"'
  local wdvoid = (`wdcfxfig' != 1)
  c_local wdcfxvoid `wdvoid'
end

* wooldid_cfxfig: whether a continuous-treatment plot matrix gets a figure, read from its row
* count and its first column (the estimates), which the bootstrap and randinf rewiring never
* change. one rule for the three places that draw or list the figures: wooldid_cfxone (the
* analytic dose figure, on the unposted matrix), wooldid_cfxplots and wooldid_plotpre (the
* posted matrices; wooldid_cfxplots also drops an earlier run's graph of the name of a matrix
* that gets no figure). it sets the caller's local wdcfxfig to 0 (no figure: the matrix has one
* row, so the plot realizes a single lattice level; or, for a dose matrix, fewer than two rows
* hold an estimate), 1 (a figure: every row holds an estimate, or an ATT matrix with several
* rows), or 2 (a dose matrix with at least two rows holding an estimate and at least one
* without: a figure drawn from the matrix, so the rows without an estimate are not drawn as
* points). the second argument is ame for a dose matrix. no r-class command runs here:
* wooldid_cfxone calls it between the dose margins call and the marginsplot that reads its
* results
cap prog drop wooldid_cfxfig
prog def wooldid_cfxfig
version 16.0
  args m ame
  local f = (rowsof(`m') > 1)
  if `f' & "`ame'" == "ame" {
    local ne 0
    forval r = 1/`=rowsof(`m')' {
      if `m'[`r', 1] < . local ++ne
    }
    if `ne' < 2 local f 0
    else if `ne' < rowsof(`m') local f 2
  }
  c_local wdcfxfig `f'
end

* matlist's default is one general format for the whole matrix, which puts a p of 1.84e-21
* beside a t of 13.07929 where every comparator prints 0.000 and 13.08. This builds matlist's
* cspec() and rspec() from the matrix's own names, so no call site hard-codes a column count
* and a table that gains a column cannot break: statistics get two decimals, p-values three,
* the relative-year column prints as the integer it is, and everything else keeps a general
* format so no estimate loses precision.
* Note the exact-match rule on p-values - the summary-statistics table has columns p25 and
* p75, which are percentiles and must stay on the general format.
* rspec() is required with cspec() and takes one character per horizontal rule: a "-" draws
* one, a "&" does not, and the count is rows + 2, independent of how many row-equation groups
* the table carries. The rules go where matlist's own default puts them - under the header, at
* every equation-group boundary, and at the foot - so only the number formatting differs.
cap prog drop wooldid_mlfmt
prog def wooldid_mlfmt
version 16.0
  syntax , mat(string)
  local wdmrn : rowfullnames `mat'
  * the results come back as two fixed caller locals, wdmlfmt and wdmlfmtr, which the caller
  * cannot rename - so every `matlist X, cspec(`wdmlfmt') rspec(`wdmlfmtr')' must be
  * immediately preceded by this program's call for that matrix. reusing a previous table's
  * macros is not a cosmetic slip: on Stata 19 MP a cspec whose column count is short gives
  * r(198) "& or | expected", too long gives "extraneous input in cspec()", and a short rspec
  * gives "too few specifications in rspec()" - so a mispaired format string aborts a completed
  * estimation mid-display, and the shell's WOOLDID_LASTRC marker then refuses the replay. the
  * widths below: 12 is matlist's own default minimum row-label width, 26 the cap that keeps
  * the label column from pushing the statistics off the line (matlist abbreviates a longer
  * name with a tilde rather than truncating). only the text after ":" is measured on
  * equation-prefixed rownames, because matlist prints the equation name on a line of its own
  local wdmw 12
  foreach wdmn of local wdmrn {
    local wdmnm = cond(strpos("`wdmn'", ":") > 0, substr("`wdmn'", strpos("`wdmn'", ":") + 1, .), "`wdmn'")
    if strlen("`wdmnm'") > `wdmw' local wdmw = strlen("`wdmnm'")
    if strlen("`wdmn'") > `wdmw' & strpos("`wdmn'", ":") == 0 local wdmw = strlen("`wdmn'")
  }
  if `wdmw' > 26 local wdmw 26
  local wdmf "& %-`wdmw's |"
  foreach wdmc in `: colnames `mat'' {
    local wdmc1 = lower("`wdmc'")
    * %7.0g. the relyr column is an integer horizon (wooldid_intgate refuses non-integer t
    * and ttre), which %7.0g prints as %7.0f would. display only: no e() value changes
    if "`wdmc1'" == "relyr" | substr("`wdmc1'", 1, 6) == "numpre" local wdmf `wdmf' %7.0g &
    else if "`wdmc1'" == "p" | "`wdmc1'" == "pvalue" | substr("`wdmc1'", 1, 2) == "p_" local wdmf `wdmf' %8.3f &
    else if "`wdmc1'" == "t" | "`wdmc1'" == "z" | substr("`wdmc1'", 1, 2) == "t_" | substr("`wdmc1'", 1, 2) == "z_" local wdmf `wdmf' %8.2f &
    else local wdmf `wdmf' %10.0g &
  }
  * character 1 governs the rule ABOVE the header, which the default does not draw; the next
  * one sits under the header, which it does; then one per row, ruled at each equation-group
  * boundary; and the last is the foot, which the default leaves open
  local wdmr "&-"
  local wdmprev "~~none~~"
  local wdmfirst 1
  foreach wdmn of local wdmrn {
    local wdmeq = cond(strpos("`wdmn'", ":") > 0, substr("`wdmn'", 1, strpos("`wdmn'", ":") - 1), "")
    if `wdmfirst' local wdmfirst 0
    else if "`wdmeq'" != "`wdmprev'" local wdmr "`wdmr'-"
    else local wdmr "`wdmr'&"
    local wdmprev "`wdmeq'"
  }
  local wdmr "`wdmr'&"
  c_local wdmlfmt `"`wdmf'"'
  c_local wdmlfmtr `"`wdmr'"'
end

* ============================================================================
* reduce the per-row Ibragimov-Muller degrees of freedom collected at the six IM ttest
* sites and align e(df_r) with them. eclass so the ereturns survive the return (same
* reason wooldid_ptp is eclass); called only after wooldid_worker's ereturn post, so it
* adds to an existing e() rather than replacing it. kept out of wooldid_worker for
* compiled-size headroom.
* ana() is a string, not an integer option, so a poisson fit with no e(df_r) can pass "."
cap prog drop wooldid_imdf
prog def wooldid_imdf, eclass
version 16.0
  syntax , dfl(string) [ana(string)]
  local wdimin .
  local wdimax .
  mata: st_local("wdimin", strofreal(min(strtoreal(tokens(st_local("dfl"))))))
  mata: st_local("wdimax", strofreal(max(strtoreal(tokens(st_local("dfl"))))))
  * a degenerate reduction leaves e(df_r) exactly as posted: never post a missing df, for the
  * fallback as much as for the IM value
  if `wdimin' <= 0 | `wdimin' >= . exit
  if "`ana'" != "" & "`ana'" != "." ereturn hidden scalar df_r_analytic = `ana'
  ereturn scalar df_r = `wdimin'
  ereturn scalar imdf_min = `wdimin'
  ereturn scalar imdf_max = `wdimax'
end

* ============================================================================
* e(V) is diag(se^2): wooldid estimates no cross-estimate covariance, so a test or lincom
* spanning two of its rows is not valid in general. For one family of rows that is an
* accounting gap rather than a missing estimate. Every reported relative-period effect of an
* event-study family comes from a single margins call, so that call's r(V) is their complete
* joint covariance; wooldid captures it and posts it as e(V_es_*), where only honestdid,
* pretrendtest() and the simultaneous band read it. wooldid_vsplice (further below) copies those
* genuine within-family covariances into the corresponding diagonal blocks of e(V), so that a
* cross-horizon test or lincom becomes valid on the posted matrix.
* Scope is the event-study blocks and nothing else. Every off-diagonal between two families,
* or between a family and a pooled estimate, stays zero - three modes have no delta-method
* object at all, and the pooled effect is a linear combination of the horizons, so the general
* matrix would be rank-deficient by construction rather than by accident. No new estimation
* happens there.
* Labelling is help text plus a stored marker - e(wdid_vcvstate) becomes "analytic-blocks"
* and e(wdid_vblocks) names the families actually spliced - and deliberately no footer under
* the printed table.
* eclass because its ereturns must survive the return, the way wooldid_imdf's do; kept out
* of wooldid_worker for compiled-size headroom.
* ============================================================================
* simultaneous (sup-t / uniform) confidence bands over an event study's horizons, defaulted
* off, behind simultaneousbands. This posts the endpoints for export, the plot layer draws
* them, and wooldid_esbtab copies them into two columns of the results tables, beside the
* per-row pointwise intervals the tables keep.
* Both engines are here, chosen by mode():
*   bootstrap - the upper quantile over replications of the largest studentized deviation,
*               one pass over the coefficient accumulator. Called
*               from wooldid_bootwire, after the coefficient tables are rewired.
*   analytic  - simulated from the family's own covariance e(V_es_*), as a multivariate t
*               with the regression's residual df - dfr(), the df of the pointwise margins
*               intervals - or as a normal when there are none. Called from
*               wooldid_worker, after it posts the results tables. Deliberately reads
*               e(V_es_*) and not the e(V) blocks the
*               splice writes: the two hold the same numbers, but reading the family
*               matrix directly means the band does not depend on whether the splice fired.
* The analytic draw runs on a per-family seed, from rseed() when it is given and otherwise from
* a fixed internal seed, with the caller's RNG state saved and restored around it, so the band
* is reproducible, does not depend on where the user's stream happens to be, and does not
* disturb it.
* Under randinf() neither engine runs: validate refuses the combination.
cap prog drop wooldid_esband
prog def wooldid_esband, eclass
version 16.0
  syntax , mode(string) [level(real 95) sgl(string) acc(string) obsb(string) nd(integer 100000) dfr(string) vheld(string) rseed(string)]
  if `level' <= 0 | `level' >= 100 local level = 95
  * the analytic engine's reference distribution: the regression's residual df, the df the
  * pointwise margins intervals use, or missing (normal) when there are none
  local wdsdf .
  if "`dfr'" != "" & "`dfr'" != "." {
    if real("`dfr'") > 0 & real("`dfr'") < . local wdsdf = real("`dfr'")
  }
  * bootwire's family list, so the two engines agree on what a family is
  local wdsfl att att_it ame ame_it
  foreach wdss of local sgl {
    local wdsfl `wdsfl' att_s`wdss' att_it_s`wdss' ame_s`wdss' ame_it_s`wdss'
  }
  * the caller's RNG state is saved here and restored after the loop, so the simulated
  * analytic band never disturbs the user's stream. the seed itself is set per family inside
  * the loop - see the note there
  local wdsrng
  if "`mode'" != "bootstrap" local wdsrng `c(rngstate)'
  local wdsdone
  * families that were attempted and produced no band are collected here and named in a caution
  * below (names only, space-separated), so a user is not left with a dashed band on the ATT
  * figure, none on the AME_it figure, and nothing said. An attempted family is one whose
  * inputs are present: the kernels return an empty reason for a family merely absent from
  * this run, and those are not named.
  * The one kind of absent family that is named is one whose e(V_es_*) the worker withheld under
  * cell containment (vheld, analytic engine only)
  local wdsnoband
  foreach wdsk of local wdsfl {
    * the e(b)/e(V) row-name prefix for this family (worker: rownamespool, then the _SG
    * injection) - the same rule wooldid_vsplice uses
    local wdsb `wdsk'
    local wdsg
    if regexm("`wdsk'", "^(.+)_s([0-9]+)$") {
      local wdsb = regexs(1)
      local wdsg = regexs(2)
    }
    local wdspx = cond("`wdsg'" == "", "ES_`wdsb'_", "ES_`wdsb'_SG`wdsg'_")
    if strlen("esband_`wdsk'") > 32 continue
    tempname SB
    local wdscrit .
    local wdsn .
    local wdsm 0
    local wdsbwhy
    if "`mode'" == "bootstrap" {
      * cap: see the note in wooldid_vsplice (a `clear mata' before the call on a do-loaded build).
      * continue and not exit - the c(rngstate) restore at the end of this loop must run, or a
      * run that asked for a band would leak the band's seed into the caller's stream.
      * With every family skipped the named caution below fires
      cap mata: st_local("wdsm", strofreal(wooldid_bootband("`acc'", "`obsb'", "`wdspx'", `level', "`SB'", "wdscrit", "wdsn", "wdsbwhy")))
      if _rc != 0 continue
    }
    else {
      * the seed is set per family, derived from a base seed and the family's own name
      * rather than from the loop position: that is what makes a family's critical value
      * independent of which other families this run happens to band, so adding subgroups() or an
      * estimand cannot move an unrelated family's band in its low-order digits. the base is the
      * user's rseed() when given, otherwise the fixed internal seed 20260907; the sum is taken
      * modulo 2^31, which leaves every sum up to 2,147,483,647 unchanged and keeps the seed in
      * Stata's range. reproducibility is unaffected, and the caller's stream is still saved and
      * restored around the loop
      local wdsbase = cond("`rseed'" != "", "`rseed'", "20260907")
      local wdsseed `wdsbase'
      cap mata: st_local("wdsseed", strtrim(strofreal(mod(`wdsbase' + mod(sum(ascii(st_local("wdsk")) :* (1..strlen(st_local("wdsk")))), 1000000), 2147483648), "%12.0f")))
      set seed `wdsseed'
      cap confirm matrix e(V_es_`wdsk')
      local wdsrc1 = _rc
      cap confirm matrix e(b_es_`wdsk')
      if `wdsrc1' != 0 | _rc != 0 {
        if `:list wdsk in vheld' local wdsnoband `wdsnoband' `wdsk'
        continue
      }
      tempname BV BB
      matrix `BV' = e(V_es_`wdsk')
      matrix `BB' = e(b_es_`wdsk')
      * cap + continue: see the bootstrap twin above
      cap mata: st_local("wdsm", strofreal(wooldid_esbanda("`BV'", "`BB'", `level', `nd', "`SB'", "wdscrit", `wdsdf')))
      if _rc != 0 continue
      * the analytic kernel DROPS a degenerate horizon and bands the rest, so it comes back
      * short only when fewer than two bandable horizons are left. Its two input matrices
      * were confirmed just above, so this family really was attempted
      if `wdsm' < 2 local wdsbwhy fewer than two horizons of this family have a usable variance
    }
    if `wdsm' < 2 {
      if `"`wdsbwhy'"' != "" local wdsnoband `wdsnoband' `wdsk'
      continue
    }
    ereturn matrix esband_`wdsk' = `SB'
    if strlen("esband_crit_`wdsk'") <= 32 ereturn scalar esband_crit_`wdsk' = `wdscrit'
    if "`mode'" == "bootstrap" & strlen("esband_n_`wdsk'") <= 32 ereturn scalar esband_n_`wdsk' = `wdsn'
    local wdsdone `wdsdone' `wdsk'
  }
  if "`wdsrng'" != "" set rngstate `wdsrng'
  if "`wdsdone'" == "" {
    wooldid_lead dis as text "{p 0 4 2}Caution: no simultaneous bands could be built, for want of sufficient event study data with valid VCV information.{p_end}"
    exit
  }
  * some families banded and some did not - say which. the bootstrap kernel leaves out a
  * structural-zero horizon of a dose family and refuses a whole family for any other
  * unusable horizon (its critical value is a maximum taken replication by replication, so a
  * horizon that cannot supply a denominator at every retained replication changes what the
  * maximum is over), while the analytic kernel drops any unusable horizon and bands the
  * rest; the kernels' reasons (wdsbwhy) mark a family as attempted and are not printed
  local wdsnoband : list retokenize wdsnoband
  if "`wdsnoband'" != "" {
    wooldid_lead dis as text "{p 0 4 2}Caution: a simultaneous band was drawn for some event-study families and not others. No band for: `wdsnoband'.{p_end}"
  }
  ereturn local esband_engine = cond("`mode'" != "bootstrap", "analytic-simulated", "bootstrap")
  ereturn local esband_families `wdsdone'
  ereturn scalar esband_level = `level'
  if "`mode'" != "bootstrap" ereturn scalar esband_ndraw = `nd'
  * the typed rseed() that seeded the analytic band (e(boot_seed) and e(ri_seed) are its
  * counterparts)
  if "`mode'" != "bootstrap" & "`rseed'" != "" ereturn local esband_seed `rseed'
  wooldid_esbtab , fams(`wdsdone') sgl(`sgl')
end

* the band columns of the results tables, called by wooldid_esband once a band is posted.
* e(wdidmainresults) and each e(wdidsgresults_<sg>) are reposted under the same names with two
* columns inserted before relyr, lb<L>_sb and ub<L>_sb, named from the pointwise interval
* columns 5 and 6 so <L> is the same level text. On an event-study row of a family that got a
* band they hold the band's lower and upper endpoint for that row's relative period, copied
* from e(esband_<family>) for the main table and e(esband_<family>_s<sg>) for a subgroup
* table; every other cell of the two columns is missing. Rows are matched the way
* wooldid_esbandv matches them: the row equation ES_<family> (unsuffixed in the subgroup
* tables), and relyr equal to the band's row 3. Columns 1 to 6 and relyr keep their values and
* their row and column names, and relyr stays the last column
cap prog drop wooldid_esbtab
prog def wooldid_esbtab, eclass
version 16.0
  syntax , [fams(string) sgl(string)]
  foreach wdtk in main `sgl' {
    local wdtm = cond("`wdtk'" == "main", "wdidmainresults", "wdidsgresults_`wdtk'")
    local wdts = cond("`wdtk'" == "main", "", "_s`wdtk'")
    cap confirm matrix e(`wdtm')
    if _rc != 0 continue
    tempname M N SB
    matrix `M' = e(`wdtm')
    local wdtc = colnumb(`M', "relyr")
    * only the seven-column layout is widened, so a table that already carries the band
    * columns is left as it is
    if `wdtc' >= . | `wdtc' != 7 | colsof(`M') != 7 continue
    local wdtr = rowsof(`M')
    local wdtc0 = `wdtc' - 1
    local wdtc1 = `wdtc' + 1
    local wdtcn : colnames `M'
    local wdtnn
    forval wdtj = 1/`wdtc0' {
      local wdtnn `wdtnn' `: word `wdtj' of `wdtcn''
    }
    local wdtnn `wdtnn' `: word 5 of `wdtcn''_sb `: word 6 of `wdtcn''_sb relyr
    matrix `N' = `M'[1..., 1..`wdtc0'], J(`wdtr', 2, .), `M'[1..., `wdtc']
    local wdtrn : rowfullnames `M'
    matrix rownames `N' = `wdtrn'
    matrix colnames `N' = `wdtnn'
    local wdteq : roweq `M'
    forval wdtr1 = 1/`wdtr' {
      local wdte : word `wdtr1' of `wdteq'
      if substr("`wdte'", 1, 3) != "ES_" | `M'[`wdtr1', `wdtc'] >= . continue
      local wdtf = substr("`wdte'", 4, .) + "`wdts'"
      local wdtin : list posof "`wdtf'" in fams
      if `wdtin' == 0 continue
      cap confirm matrix e(esband_`wdtf')
      if _rc != 0 continue
      matrix `SB' = e(esband_`wdtf')
      if rowsof(`SB') < 3 continue
      forval wdtk1 = 1/`=colsof(`SB')' {
        if `SB'[3, `wdtk1'] == `M'[`wdtr1', `wdtc'] {
          matrix `N'[`wdtr1', `wdtc'] = `SB'[1, `wdtk1']
          matrix `N'[`wdtr1', `wdtc1'] = `SB'[2, `wdtk1']
        }
      }
    }
    ereturn matrix `wdtm' = `N'
  }
end

* ============================================================================
* the plot layer. Fills __wdsblo/__wdsbhi on the plot dataset from the stored band of one
* family and hands back the twoway layer that draws them, empty when the family has no band -
* so the figure is untouched on a run that did not ask for a band, and on replay of a store
* that holds none. Reading the endpoints from e() rather than recomputing them is what makes
* replay work. The planted reference row(s) get a 0/0 band, the zero-width point the shading
* draws there.
cap prog drop wooldid_esbandv
prog def wooldid_esbandv
version 16.0
  syntax , fam(string) [sfx(string)]
  cap drop __wdsblo
  cap drop __wdsbhi
  c_local wdsblayer
  cap confirm matrix e(esband_`fam'`sfx')
  if _rc != 0 exit
  tempname WSB
  matrix `WSB' = e(esband_`fam'`sfx')
  * THE STORED BAND IS READ ENTIRELY BY ROW POSITION below: row 1 lower endpoint, row 2
  * upper, row 3 the relative year to match on; the columns are the surviving horizons.
  * That layout is produced by wooldid_esbanda and its bootstrap twin wooldid_bootband,
  * which do attach a real rowstripe - this program never reads it, so inserting a row (a
  * critical value, a count) ahead of those three draws a band from the wrong series with
  * no error. This guard and the `cap confirm' above drop the band for THIS FAMILY with no
  * message, while wooldid_esband's caution fires only when NO family got a band at all:
  * under simultaneousbands a user can get a dashed band on the ATT figure, none on the
  * AME_it figure, and be told nothing
  if rowsof(`WSB') < 3 exit
  qui gen double __wdsblo = .
  qui gen double __wdsbhi = .
  forval wsbc = 1/`=colsof(`WSB')' {
  * `sfx' is in the e() KEY above and deliberately not in this row match, because the two
  * namespaces really do differ: wooldid_esband stores bands keyed by family-plus-subgroup
  * (att_s3, att_it_s3), while the plot frame's rownamesvar comes from the row equations of
  * e(wdidsgresults_3), which are NOT suffixed (the _SG3_ injection touches only the stacked
  * e(b)/e(V) names). "Harmonizing" this to ES_`fam'`sfx' matches nothing, leaves both
  * variables all-missing, and makes every subgroup figure's band vanish with no error -
  * the r(N) > 0 test below just returns an empty layer
    qui replace __wdsblo = `WSB'[1, `wsbc'] if rownamesvar == "ES_`fam'" & relyr == `WSB'[3, `wsbc']
    qui replace __wdsbhi = `WSB'[2, `wsbc'] if rownamesvar == "ES_`fam'" & relyr == `WSB'[3, `wsbc']
  }
  qui count if __wdsblo < . & __wdsbhi < .
  if r(N) > 0 {
    * the reference row(s) the caller planted carry the shading's 0/0 and no band column, and
    * rline joins across a missing value by default: left missing, the dashed pair ran straight
    * across the reference at full width while the shading pinched to 0 there. The band pinches
    * with it. Set only when the family has a band, so a band-less family still returns an
    * empty layer, and never counted above, so a reference row alone cannot make a layer
    qui replace __wdsblo = 0 if rownamesvar == "reference"
    qui replace __wdsbhi = 0 if rownamesvar == "reference"
    c_local wdsblayer (rline __wdsblo __wdsbhi relyr, lpattern(dash) lcolor(navy))
  }
end

cap prog drop wooldid_vsplice
prog def wooldid_vsplice, eclass
version 16.0
  syntax , [sgl(string)]
  cap confirm matrix e(V)
  if _rc != 0 exit
  * the family list is bootwire's, so the two engines agree on what a family is
  local wdvfl att att_it ame ame_it
  foreach wdvs of local sgl {
    local wdvfl `wdvfl' att_s`wdvs' att_it_s`wdvs' ame_s`wdvs' ame_it_s`wdvs'
  }
  tempname WV
  matrix `WV' = e(V)
  local wdvdone
  local wdvnp 0
  foreach wdvk of local wdvfl {
    cap confirm matrix e(V_es_`wdvk')
    if _rc != 0 continue
    * e(V) names an overall family's rows ES_<key>_<horizon> and a subgroup's
    * ES_<base>_SG<sg>_<horizon> (worker: rownamespool, then the _SG injection)
    local wdvb `wdvk'
    local wdvg
    if regexm("`wdvk'", "^(.+)_s([0-9]+)$") {
      local wdvb = regexs(1)
      local wdvg = regexs(2)
    }
    local wdvpx = cond("`wdvg'" == "", "ES_`wdvb'_", "ES_`wdvb'_SG`wdvg'_")
    tempname WE
    matrix `WE' = e(V_es_`wdvk')
    local wdvn 0
    * a `clear mata' typed before the call drops wooldid's own Mata kernels. An adopath-resolved
    * ado recovers, since Stata re-reads the file when a function is missing; a `do <path>' load
    * - the test suite - does not (test_preflight clears Mata between its runs).
    * So a missing kernel is caught rather than raised: the run keeps its analytic-diagonal e(V)
    * instead of dying r(3499). Exiting is right, not continuing: if the kernel is gone it is gone
    * for every family, and there is no state to restore here.
    cap mata: st_local("wdvn", strofreal(wooldid_vspl("`WV'", "`WE'", "`wdvpx'")))
    if _rc != 0 exit
    if `wdvn' > 0 {
      local wdvdone `wdvdone' `wdvk'
      local wdvnp = `wdvnp' + `wdvn'
    }
  }
  if "`wdvdone'" == "" exit
  * repost, not post: `ereturn repost V=' replaces the matrix without re-running the
  * screen that `ereturn post' applies (measured: repost accepts an indefinite matrix and
  * a -1e100 diagonal verbatim), so the sentinel rows the partial-identification rescue
  * wrote survive the splice exactly as they were posted
  cap ereturn repost V = `WV'
  if _rc != 0 exit
  ereturn hidden local wdid_vcvstate analytic-blocks
  ereturn hidden local wdid_vblocks `wdvdone'
  ereturn hidden scalar wdid_vblockn = `wdvnp'
end

cap prog drop wooldid_sgdeg
prog def wooldid_sgdeg, eclass
version 16.0
  * withhold the inference of the subgroup pairwise contrasts whose analytic covariance is
  * numerically rank-deficient in the contrast direction.
  *
  * TWO MODES (see the gates at the call sites). On the analytic path, under every safety()
  * setting, columns 2-6 of each flagged row of e(pwsgs) and the across-subgroup equality
  * tests covering those rows are blanked, and wooldid_display prints the caution. Under
  * randinf() (`ri') columns 2-6 of each flagged row are blanked too, silently, and the
  * equality tests are left alone: that matrix is the observed analytic table
  * e(ri_analytic_pwsgs) keeps, column 2 is the se_ana wooldid_rijnt displays, the
  * contrasts are rerandomized as coefficient differences from column 1, and in the displayed
  * table wooldid_rijnt blanks column 3 and refills columns 4-6 from the randomization-inference
  * kernel, which also supplies the equality tests. Under bootstrap() the observed fit does
  * not run this program: wooldid_bootjnt owns those cells.
  *
  * DETECTION. Rebuild the
  * level covariance of the subgroup effects by polarisation from the two standard-error
  * columns already in hand, C_ab = (V_a + V_b - V_ab)/2, and reject a numerically singular
  * correlation matrix. Per pairwise row that is the implied correlation
  *     rho = (V_a + V_b - V_ab) / (2*sqrt(V_a*V_b)) ,
  * and at two subgroups it is the only form carrying information: the chain-contrast
  * covariance is then 1x1 and its correlation matrix is [1], so an eigen guard on it
  * cannot fire there. The eigen form on the m x m level correlation matrix is equivalent at
  * m = 2 (min/max eigenvalue = (1-rho)/(1+rho)) and is the generalisation if a family-level
  * test is ever wanted at m > 2.
  * The TOLERANCE is deliberately NOT a floating-point rank tolerance such as 1e-8, which
  * is inert on this failure. The failure presents as a near-unit implied correlation: on
  * a two-subgroup binary fixture the affected rows sit at rho .997 to .999 under cluster(i)
  * against rho about .50 under robust, and there the contrast standard errors are 1/44 and
  * 1/20 of their robust counterparts. The cut is 1 - 1e-2, which catches those and still sits
  * half the range away from a healthy design; a cut at 1 - 1e-3 leaves rows reporting a
  * contrast standard error twenty times too small. It is a judgment call, and lives in ONE
  * local below so it can be moved.
  syntax , [ri]
  * the contrasts and equality tests over a structural-zero dose level or a withheld
  * pre-treatment dose row (wooldid_sgzero). Run first: the screen below skips those rows anyway,
  * since one of their two level standard errors is missing or absent
  wooldid_sgzero , `ri'
  cap confirm matrix e(pwsgs)
  if _rc != 0 exit
  local sgl `e(wdid_sglist)'
  if wordcount("`sgl'") < 2 exit
  * the tolerance: a row is flagged when 1 - rho < this
  local wdsgdtol 1e-2
  tempname pw
  matrix `pw' = e(pwsgs)
  * the per-subgroup level tables, read once. their rows are "main:att", "pretreatment:ame",
  * ... - the same (eq, item) keys wooldid_bootjnt's positional walk builds.
  foreach sg of local sgl {
    cap confirm matrix e(wdidsgresults_`sg')
    if _rc != 0 continue
    tempname wsg`sg'
    matrix `wsg`sg'' = e(wdidsgresults_`sg')
    local wsgn`sg' : rowfullnames `wsg`sg''
  }
  local wdsgdn 0
  local wdsgdrows
  local wdsgdfam
  local prn : rowfullnames `pw'
  local rr 0
  foreach rn of local prn {
    local ++rr
    * the eq/name split and the (eq, item) key, byte-for-byte the walk wooldid_bootjnt uses on
    * the same matrix; with three or more subgroups stata marks the base level in the row name
    gettoken eqn nmn : rn, parse(":")
    local nmn = subinstr("`nmn'", ":", "", 1)
    local ispre = strpos("`eqn'", "pre") > 0
    local item = subinstr("`eqn'", "pre", "", 1)
    local item = subinstr("`item'", "_", "", 1)
    if !`ispre' local item `eqn'
    local eqwant = cond(`ispre', "pretreatment", "main")
    if !regexm("`nmn'", "^([0-9]+)(bn?)?vs([0-9]+)(bn?)?([.].*)?$") continue
    local sga = regexs(1)
    local sgb = regexs(3)
    local sea .
    local seb .
    local kk 0
    foreach wn of local wsgn`sga' {
      local ++kk
      if "`wn'" == "`eqwant':`item'" local sea = `wsg`sga''[`kk', 2]
    }
    local kk 0
    foreach wn of local wsgn`sgb' {
      local ++kk
      if "`wn'" == "`eqwant':`item'" local seb = `wsg`sgb''[`kk', 2]
    }
    if `sea' >= . | `seb' >= . | `sea' <= 0 | `seb' <= 0 continue
    local sed = `pw'[`rr', 2]
    * a MISSING contrast standard error COUNTS AS rank-deficient: it is the extreme of the
    * same failure, and on
    * the binary path `sgpost' is still set there, so the chain test or its overjoint fallback
    * can still have posted an equality p that must be withheld. Blanking an already-blank row
    * is idempotent; withholding the family's equality test is the point. Fast mode and the
    * AMESE scrub never reach this line: both blank columns 2-6 of the LEVEL matrices too, so
    * the level-standard-error check above has already skipped those rows. A contrast standard
    * error of exactly 0 gives rho >= 1 and is flagged.
    local rho = cond(`sed' >= ., 2, (`sea'^2 + `seb'^2 - `sed'^2)/(2*`sea'*`seb'))
    if `rho' <= 1 - `wdsgdtol' continue
    local ++wdsgdn
    local wdsgdrows `wdsgdrows' `rr'
    local wdsgds = cond(`ispre', "joint_pre_`item'_allsgssame", "joint_`item'_allsgssame")
    if strpos(" `wdsgdfam' ", " `wdsgds' ") == 0 local wdsgdfam `wdsgdfam' `wdsgds'
  }
  if `wdsgdn' == 0 exit
  * the withholding state: the count and the mode, read back by wooldid_display so replay
  * reproduces the caution
  ereturn hidden scalar wdid_sgdegen = `wdsgdn'
  * both modes blank columns 2-6 of each flagged row: the analytic standard error and the
  * statistic, p-value and interval computed from it. Under randinf() that matrix is the one
  * wooldid_rijnt snapshots as e(ri_analytic_pwsgs) and then rewires: it rerandomizes
  * coefficient differences from column 1, blanks column 3 under ritstat and refills 4-6
  * itself, so the displayed table keeps its randomization inference and only se_ana
  * (and, outside ritstat, t_ana) is blank there. The
  * equality tests under randinf() are randomization tests and stand, and no caution prints on
  * that branch
  foreach cc of local wdsgdrows {
    forval jj = 2/6 {
      matrix `pw'[`cc', `jj'] = .
    }
  }
  if "`ri'" != "" {
    ereturn hidden local wdid_sgdegenact ri
    ereturn matrix pwsgs = `pw'
    exit
  }
  * the analytic path: withhold under every safety() setting
  ereturn hidden local wdid_sgdegenact blank
  ereturn matrix pwsgs = `pw'
  * the equality tests are blanked to MISSING, not dropped - the convention the bootstrap and
  * randomization-inference paths already use for a withheld allsgssame scalar
  foreach s of local wdsgdfam {
    if "`e(`s')'" != "" ereturn scalar `s' = .
  }
end

* the subgroup contrasts and across-subgroup equality tests that involve a level which is a
* structural zero get no inference. Such a level is a subgroup's dose (ame) row whose estimate
* is exactly 0 with no standard error (every dose-slope term it sums was dropped), or a
* pre-treatment ame row its subgroup table withheld (e(wdid_sgnopre) with the row ame, as when
* the ame block is voided). Only dose rows count: a table that withheld every pre-treatment row
* does not. A contrast with one is the
* other subgroup's level tested against a 0 that was never estimated, with that level's own
* standard error. Read from the observed results: the per-subgroup tables, e(pwsgs) and
* e(wdid_sgnopre). Three modes. Called by wooldid_sgdeg on the analytic path: columns 2-6 of
* each such row of e(pwsgs) are blanked (the estimate stays) and the equality tests over those
* levels are posted as missing, as wooldid_sgdeg posts the tests it withholds. ri (wooldid_sgdeg
* on the randomization-inference observed fit): the same columns are blanked in the table
* e(ri_analytic_pwsgs) keeps, so se_ana and t_ana are blank there; wooldid_rijnt leaves those
* contrasts and tests out of randomization inference itself. list (the shell, before
* wooldid_bootwire): nothing is changed; the caller's wdzrows gets the e(pwsgs) row numbers and
* wdzfam the equality-test names, which wooldid_bootjnt leaves without bootstrap inference.
* Nothing prints. The only replications that run wooldid_sgdeg, and so this program, are those
* of randinf() under ritstat; nothing reads their e(pwsgs) or equality tests
cap prog drop wooldid_sgzero
prog def wooldid_sgzero, eclass
version 16.0
  syntax , [ri list]
  c_local wdzrows
  c_local wdzfam
  cap confirm matrix e(pwsgs)
  if _rc != 0 exit
  local sgl `e(wdid_sglist)'
  if wordcount("`sgl'") < 2 exit
  local wdznop `e(wdid_sgnopre)'
  local wdznopr `e(wdid_sgnoprerow)'
  foreach sg of local sgl {
    local wzn`sg'
    cap confirm matrix e(wdidsgresults_`sg')
    if _rc != 0 continue
    tempname wz`sg'
    matrix `wz`sg'' = e(wdidsgresults_`sg')
    local wzn`sg' : rowfullnames `wz`sg''
  }
  tempname pw
  matrix `pw' = e(pwsgs)
  local prn : rowfullnames `pw'
  local rr 0
  local wdzrows
  local wdzfam
  foreach rn of local prn {
    local ++rr
    * the eq/name split and the (eq, item) key of wooldid_sgdeg's walk of the same matrix
    gettoken eqn nmn : rn, parse(":")
    local nmn = subinstr("`nmn'", ":", "", 1)
    local ispre = strpos("`eqn'", "pre") > 0
    local item = subinstr("`eqn'", "pre", "", 1)
    local item = subinstr("`item'", "_", "", 1)
    if !`ispre' local item `eqn'
    local eqwant = cond(`ispre', "pretreatment", "main")
    if !regexm("`nmn'", "^([0-9]+)(bn?)?vs([0-9]+)(bn?)?([.].*)?$") continue
    local sga = regexs(1)
    local sgb = regexs(3)
    local wdz 0
    foreach s in `sga' `sgb' {
      local kk 0
      local found 0
      foreach wn of local wzn`s' {
        local ++kk
        if "`wn'" != "`eqwant':`item'" continue
        local found 1
        if strpos("`item'", "ame") == 1 & `wz`s''[`kk', 1] == 0 & `wz`s''[`kk', 2] >= . local wdz 1
      }
      if !`found' & `ispre' {
        local wdzp : list posof "`s'" in wdznop
        local wdzr
        if `wdzp' > 0 local wdzr : word `wdzp' of `wdznopr'
        if "`wdzr'" == "ame" & strpos("`item'", "ame") == 1 local wdz 1
      }
    }
    if !`wdz' continue
    local wdzrows `wdzrows' `rr'
    local wdzs = cond(`ispre', "joint_pre_`item'_allsgssame", "joint_`item'_allsgssame")
    if strpos(" `wdzfam' ", " `wdzs' ") == 0 local wdzfam `wdzfam' `wdzs'
  }
  if "`wdzrows'" == "" exit
  if "`list'" != "" {
    c_local wdzrows `wdzrows'
    c_local wdzfam `wdzfam'
    exit
  }
  foreach cc of local wdzrows {
    forval jj = 2/6 {
      matrix `pw'[`cc', `jj'] = .
    }
  }
  ereturn matrix pwsgs = `pw'
  if "`ri'" != "" exit
  foreach s of local wdzfam {
    if "`e(`s')'" != "" ereturn scalar `s' = .
  }
end

* THE PART MAP. This program's entire control flow is `part(string)', matched by string
* equality with NO else - so an unknown or mistyped part prints nothing and returns 0, the
* silent-option failure this codebase has been bitten by before. Five parts, and four
* callers take different subsets:
*   1      header, the iteffects block (existence-gated on e(iteffects)), summary statistics,
*          the main table
*   roth   REPLAY ONLY - wooldid_ptpshow, the Roth pre-trend block; on a live run wooldid_ptp
*          calls wooldid_ptpshow itself, between part(1) and part(2), from the worker on a
*          plain run and from the shell on the bootstrap path
*   2      subgroup tables, pairwise contrasts
*   ri     randomization-inference footer, existence-gated on e(ri_method)
*   boot   bootstrap footer, existence-gated on e(boot_method)
* The shell's replay calls all five in order; the randinf path calls 1, 2, ri (no roth -
* validate refuses pretrendtest under randinf); the bootstrap path calls 1, wooldid_ptp,
* 2, boot; the worker calls 1 and 2 only, and only when neither engine is active. The two
* engine footers are mutually exclusive by their gates, so replaying the other kind prints
* nothing rather than erroring.
* the lead blank line of the message block. Messages printed before the results header (the
* cautions and notes of the checks, the verbose narration) form one block between the command
* line and the header, with one blank line above it and one below it (the header's own, or
* the one above the replication progress lines). A display command run through this prefix,
* `wooldid_lead dis ...', prints that blank line first when WOOLDID_LEAD is armed, and disarms
* it, so only the first message of the block gets it and a run with no message prints none.
* The shell arms it for the user's own call before the worker runs (never for a replication
* nested in it) and again after a replication loop, for the cautions printed between the
* progress lines and the header; the header (part(1)) and the progress lines disarm it; the
* outermost call clears it on exit. The display command is run as given: its macros were
* expanded by the caller, macval() keeps a quote character in their text inert, but a global
* name in the expanded text would be expanded again, so a message must not carry a $ sign. A
* plain program, so the caller's r() and _rc are untouched
cap prog drop wooldid_lead
prog def wooldid_lead
version 16.0
  if "${WOOLDID_LEAD}" == "1" {
    global WOOLDID_LEAD
    dis as text " "
  }
  `macval(0)'
end

* the verbose display of the regression command, as the worker builds it, without the runs of
* spaces its empty slots leave and without a space before a comma or a closing parenthesis or
* after an opening one. Read through Mata, so the text needs no quoting
cap prog drop wooldid_vbcmd
prog def wooldid_vbcmd
version 16.0
  mata: st_local("wdvbc", subinstr(subinstr(subinstr(strtrim(stritrim(st_local("0"))), " ,", ","), " )", ")"), "( ", "("))
  dis `"`macval(wdvbc)'"'
end

cap prog drop wooldid_display
prog def wooldid_display
version 16.0
  syntax , part(string)
  * replay contract gate: e(wdid_replayv) is the version of the display contract the
  * store was written under. bump the posted value (in wooldid_worker) whenever the
  * display contract changes; the exact match here refuses cross-version replays
  * instead of misrendering a store this code does not understand
  if "`e(wdid_replayv)'" != "3" {
    dis as error "{p 0 4 2}Error: compatible stored results not found.{p_end}"
    exit 301
  }
  * mirror wooldid_esplots' existence guard - on a corrupt or fabricated store the matlist
  * below would otherwise render a synthetic 1x1 "." table (an absent e() matrix reads as a
  * missing scalar). every genuine wooldid post carries the matrix, so this cannot fire on a
  * valid store. deliberately scoped to the central matrix only: the
  * summarystats/wdidsgresults/pwsgs matlist sites remain fabrication-exposed
  cap confirm matrix e(wdidmainresults)
  if _rc != 0 {
    dis as error "{p 0 4 2}Error: compatible stored results not found.{p_end}"
    exit 301
  }

  * rehydrate the display state from e(). each local below mirrors the worker local of
  * the same meaning byte-for-byte: option/label strings come from the hidden wdid_*
  * macros (string-exact by construction), data-derived values from posted e() scalars
  * (locals were themselves "= e(...)" evaluations upstream, so re-evaluating here
  * reproduces the same strings, including "." for a never-set value)
  local y `e(depvar)'
  local vcespecifier `"`e(wdid_vcespec)'"'
  * a bootstrap run names its interval type, read from e(boot_citype) at display time;
  * e(wdid_vcespec) does not carry it, and a store without e(boot_citype) prints without it
  if "`e(boot_method)'" != "" & "`e(boot_citype)'" != "" local vcespecifier `"`vcespecifier', bootcitype(`e(boot_citype)')"'
  * a randinf() run stores its own field text (the engine's header block); it prints in the
  * form the other headers use, naming the cluster. e(wdid_vcespec) itself is unchanged
  if `"`vcespecifier'"' == "Analytic with Randomization Inference" local vcespecifier `"analytic, cluster(`e(clustvar)'), with randomization inference"'
  if `"`vcespecifier'"' == "Not Computed (Fast Mode) with Randomization Inference" local vcespecifier "not computed (fast mode), with randomization inference"
  local poisson `e(wdid_poisson)'
  local contreat `e(wdid_contreat)'
  local subgroups `e(wdid_sgvar)'
  local sglist `e(wdid_sglist)'
  * the withheld-pre-treatment disclosure, posted by wooldid_worker. absent on every run
  * that withheld nothing, and on any store written before the macro existed
  local sgnopre `e(wdid_sgnopre)'
  local sgnoprewhy `e(wdid_sgnoprewhy)'
  local sgnoprerow `e(wdid_sgnoprerow)'
  local estimandlist `e(wdid_estimands)'
  local contreatelasticitytype `e(wdid_cetype)'
  local fastnose `e(wdid_fastnose)'
  local summarystats `e(wdid_sumstats)'
  local espre `e(wdid_espre)'
  local Npre_trebase `e(wdid_nptb)'
  local Npre_rat `e(wdid_nprat)'
  local Wpre_rat `e(wdid_wprat)'
  local esfixedbaseperiod
  if "`e(estimate_type)'" == "fixed_reference_period" local esfixedbaseperiod esfixedbaseperiod
  local N = e(N)
  local Nclus = e(Nclus)
  local droppedobs = e(N_dropped)
  local r2 = e(r2)
  local r2adj = e(r2adj)
  local r2_within = e(r2_within)
  local r2_withinadj = e(r2_withinadj)
  local r2pseud = e(r2pseud)

  local poistext
  if "`poisson'" == "poisson" local poistext " Poisson Regression"
  * title suffixes: elasinj on the subgroup and pairwise titles, elasinjm on the main title
  local elasinj
  if "`contreatelasticitytype'" == "dyex" local elasinj Marginal Treatment Effects Presented as Semi-elasticities (dyex)
  * under poisson the dyex dose operator is named for what it is on the linear index (see the worker's Ceffecttype), and the main title names the scale of the effects: differences in the linear index, i.e. log points
  if "`poisson'" == "poisson" & "`contreat'" != "" & "`contreatelasticitytype'" == "dyex" local elasinj Marginal Treatment Effects Presented as Elasticities (dyex)
  local elasinjm `elasinj'
  if "`poisson'" == "poisson" local elasinjm = trim("Effects in Log Points" + cond("`elasinj'" != "", "; `elasinj'", ""))
  * under impvalues every row is the unweighted mean, over clusters, of the estimate formed inside each cluster (the ttest the worker runs on the per-cluster estimates), so the row named att is not the observation-weighted att of an ordinary run, and the heading says so. e(wdid_vcespec) is the one stored trace of the option that the display can read
  if strpos(`"`vcespecifier'"', "Ibragimov-Muller") == 1 {
    local elasinj = trim(cond("`elasinj'" != "", "`elasinj'; ", "") + "Equal-Weighted Means of Cluster-Level Estimates")
    local elasinjm = trim(cond("`elasinjm'" != "", "`elasinjm'; ", "") + "Equal-Weighted Means of Cluster-Level Estimates")
  }

  if "`part'" == "1" {
  * the header closes the message block: the lead blank line (wooldid_lead) is spent
  global WOOLDID_LEAD
  dis as result  " "
  if "`fastnose'" == "" dis as result  "Wooldid Estimation for Outcome: `y'; Standard Errors: `vcespecifier'"
  else dis as result  "Wooldid Estimation for Outcome: `y'; Standard Errors: not computed (fast mode)"
  dis as result  " "
  if "`Nclus'" != "." & "`Nclus'" != "" {
    dis as result  "N clusters = `Nclus'; N = `N' (`droppedobs' obs dropped from initial sample)"
  }
  else{
    dis as result  "N = `N' (`droppedobs' obs dropped from initial sample)"
  }
  if "`poisson'" == "" {
    if "`r2_within'" != "." {
      dis as result  "R2 = `=string(`r2', "%6.4f")'; R2adj = `=string(`r2adj', "%6.4f")'; R2-within = `=string(`r2_within', "%6.4f")'; R2-withinadj = `=string(`r2_withinadj', "%6.4f")'"
    }
    else{
      dis as result  "R2 = `=string(`r2', "%6.4f")'; R2adj = `=string(`r2adj', "%6.4f")'"
    }
  }
  else{
    dis as result  "pseudo-R2 = " %-6.4f `r2pseud'
  }

  dis as result  " "

  * cohort-by-relative-period building blocks, directly below the header - existence-gated on
  * e(iteffects), so replay reproduces it and a store without the table prints nothing. Every
  * caller runs part(1) after any bootstrap or randomization-inference rewiring of
  * e(iteffects). One blank line above it (the header's own) and two below it: printed here
  * when the summary statistics follow, and above the main-table title otherwise
  cap confirm matrix e(iteffects)
  local wdgt = (_rc == 0)
  if `wdgt' {
    tempname gtd
    matrix `gtd' = e(iteffects)
    local gtrows = rowsof(`gtd')
    dis as result "Cohort-by-Relative-Period Effects:"
    if `gtrows' <= 200 {
      tempname gtds
      * e(iteffects) is 15 columns (the stripe is set in Mata: i, onset, caltime, relyr,
      * estimate, se, p, lb<level>, ub<level>, inwindow, nobs, w_att, w_att_it, w_att_i,
      * w_att_itime). 9 is the boundary between the printed block and the export-only
      * columns, not a count of anything, and it must move if that stripe does - the slice
      * is positional, so a restripe prints the wrong columns silently. The 200-row cap keeps
      * a cohort-by-period table on high-cardinality i from burying the rest of the output.
      * The slice keeps the stripe's names, so wooldid_mlfmt gives it the formats of the
      * main, subgroup and pairwise tables (p three decimals, relyr an integer, the rest
      * general)
      matrix `gtds' = `gtd'[1..., 1..9]
      * on the display copy only (e(iteffects) keeps r1, r2, ...), each row is named by its
      * cohort and horizon: the equation i<value of i> and the row pre<k> or post<k>, as the
      * event-study rows are named, so matlist heads each cohort's rows with its name
      local gtrn
      forval gtr = 1/`gtrows' {
        local gtk = `gtds'[`gtr', 4]
        local gtrn `gtrn' i`=strofreal(`gtds'[`gtr', 1], "%18.0g")':`=cond(`gtk' < 0, "pre" + strofreal(-`gtk'), "post" + strofreal(`gtk'))'
      }
      matrix rownames `gtds' = `gtrn'
      wooldid_mlfmt , mat(`gtds')
      matlist `gtds', cspec(`wdmlfmt') rspec(`wdmlfmtr')
    }
    else dis as text "{p 2 4 2}(`gtrows' rows; table not printed - see e(iteffects)){p_end}"
    * under randinf() the cells keep their point estimates and their se, p and interval are
    * blanked (wooldid_riwire, which posts e(ri_it_blank))
    if "`e(ri_it_blank)'" == "1" dis as text "{p 0 4 2}Note: iteffects table cells not subjected to randomization inference.{p_end}"
    if "`summarystats'" != "" {
      dis as result " "
      dis as result " "
    }
  }


  if "`summarystats'" != "" {

    local contreatsummaryinjector
    if "`contreat'" != "" local contreatsummaryinjector " and Continuous Treatment Variable (c)"
    dis as result  "Summary Stats on Outcome Variable (y)`contreatsummaryinjector':"
    wooldid_mlfmt , mat(e(summarystats))
    matlist e(summarystats), cspec(`wdmlfmt') rspec(`wdmlfmtr')
    * the reference-period lines are the table's footer, as paragraphs that wrap between words.
    * the share by sample weight prints only on a weighted run, the one run where it can differ
    * from the share of observations; the store records no weight type, so the weight clause is
    * read off e(cmdline) (wooldid_wtcl)
    if "`esfixedbaseperiod'" == "" &  `espre' > 0  {
      dis as result  "{p 0 4 2}Treatment group reference period size: N = `Npre_trebase'.{p_end}"
      dis as result  "{p 0 4 2}`Npre_rat'% of pre-treatment treatment group observations are in the reference period.{p_end}"
      mata: st_local("wdwtcl", strofreal(wooldid_wtcl(st_global("e(cmdline)"))))
      if "`wdwtcl'" == "1" dis as result  "{p 0 4 2}The reference period contains `Wpre_rat'% of the pre-treatment treatment group by sample weight.{p_end}"
    }

    * the event-study composition tables belong to this descriptive block: the full estimation
    * sample's, then each subgroup's in sglist order, each after one blank line, all before the
    * main results. Each is gated on its own matrix, so a run without an event study prints none
    cap confirm matrix e(escomp)
    if _rc == 0 {
      dis as result  " "
      dis as result  "Event-Study Composition by Horizon (Full Estimation Sample):"
      * %13.4g, not %12.4g: matlist cuts a column name to the format's width, and
      * wshare_att_it is 13 characters
      matlist e(escomp), format(%13.4g)
      * the six coverage scalars, displayed here beside the composition table. cap-confirm gate
      * (they post under cap, so benign absence is possible - skip silently, matching the
      * surrounding style). neutral pool wording: "reference period" would be accurate in at most
      * one of the four reference regimes. string() prints each value without the padding a
      * fixed-width display format adds, and each item is bound whole inside an SMCL paragraph.
      * the two weights print at four significant digits, as the table's sumw columns do
      cap confirm scalar e(escomp_refN)
      if _rc == 0 {
        dis as text "{p 2 4 2}Reference-normalization pool: {bind:N = `=string(e(escomp_refN), "%9.0g")';} {bind:treated levels of i = `=string(e(escomp_refnunits), "%9.0g")';} {bind:onset cohorts = `=string(e(escomp_refncoh), "%9.0g")';} {bind:att-style weight = `=string(e(escomp_refW), "%9.4g")'}{p_end}"
        dis as text "{p 2 4 2}Entire treated estimation sample: {bind:N = `=string(e(escomp_trtN), "%9.0g")';} {bind:att-style weight = `=string(e(escomp_trtW), "%9.4g")'}{p_end}"
      }
    }
    if "`subgroups'" != "" {
      foreach sgcase in `sglist' {
        cap confirm matrix e(escomp_s`sgcase')
        if _rc == 0 {
          dis as result  " "
          dis as result  "Event-Study Composition by Horizon, Subgroup `subgroups' == `sgcase':"
          matlist e(escomp_s`sgcase'), format(%13.4g)
        }
      }
    }

  }


  ************* now show main results with matlist
  * the header ends with one blank line; the iteffects and summary statistics tables get two
  if `wdgt' | "`summarystats'" != "" {
    dis as result  " "
    dis as result  " "
  }
  dis as result  "Main`poistext' Results (Full Estimation Sample):`=cond("`elasinjm'" != "", " ", "")'`elasinjm'"
  wooldid_mlfmt , mat(e(wdidmainresults))
  matlist e(wdidmainresults), cspec(`wdmlfmt') rspec(`wdmlfmtr')

  dis as result  " "
  }

  if "`part'" == "roth" {
  * replay-only: the Roth (2022) pre-trend block from e(roth_*), by the program the live run
  * prints it with, without re-running the quadrature (the NIS computation can cost minutes).
  * on the live path wooldid_ptp calls wooldid_ptpshow itself between part(1) and part(2), so
  * this part is never run live
  wooldid_ptpshow
  }

  if "`part'" == "2" {
  * no blank line of its own here: part(1) and wooldid_ptpshow each end with one, and each
  * subgroup block below opens with a second

  * now show the sg results
  if "`subgroups'" != "" {
      foreach sgcase in `sglist' {
        dis as result  " "
        local poistext
        if "`poisson'" == "poisson" local poistext "Poisson Regression "
        dis as result  "`poistext'Results for Subgroup `subgroups' == `sgcase':`=cond("`elasinj'" != "", " ", "")'`elasinj'"
        wooldid_mlfmt , mat(e(wdidsgresults_`sgcase'))
        matlist e(wdidsgresults_`sgcase'), cspec(`wdmlfmt') rspec(`wdmlfmtr')
        * name the missing pre-treatment row. posted by wooldid_worker and read from e() so
        * replay reproduces it, as the wdid_sgdegen caution is; written in the register of the
        * horizon caution whose sibling it is - same mechanism on the whole-pre-history row
        * rather than on a single relative period
        local sgnopi : list posof "`sgcase'" in sgnopre
        if `sgnopi' > 0 {
          local sgnopr : word `sgnopi' of `sgnoprewhy'
          local sgnopq : word `sgnopi' of `sgnoprerow'
          if "`sgnopr'" == "nocells" dis as text "{p 0 4 2}Caution: subgroup {bind:`subgroups' == `sgcase'} has no usable pre-treatment observations outside the reference period, so it has no pre-treatment row.{p_end}"
          else if "`sgnopq'" == "ame" dis as text "{p 0 4 2}Caution: the pre-treatment ame of `contreat' for subgroup {bind:`subgroups' == `sgcase'} is not estimable, so its pre-treatment ame row is omitted.{p_end}"
          else dis as text "{p 0 4 2}Caution: the pre-treatment average(s) for subgroup {bind:`subgroups' == `sgcase'} are not estimable.{p_end}"
        }
        dis as result  " "
      }
    * having shown the main sg materials, show the pairwise comparisons
    if wordcount("`sglist'") > 1 {
      dis as result  " "
      dis as result  "Pairwise Comparisons of Different Subgroups' Estimates:`=cond("`elasinj'" != "", " ", "")'`elasinj'"
      wooldid_mlfmt , mat(e(pwsgs))
      matlist e(pwsgs), cspec(`wdmlfmt') rspec(`wdmlfmtr')
      * the withholding caution, posted by wooldid_sgdeg on the analytic path and read from e()
      * so replay reproduces it; the randinf() branch blanks se_ana without a caution
      if "`e(wdid_sgdegenact)'" == "blank" dis as text "{p 0 4 2}Caution: degenerate covariance for subgroup effect estimates. The contrast for `e(wdid_sgdegen)' pairwise row(s), and related subgroup equality tests, have had SEs and inference withheld.{p_end}"
      dis as result " "
      * the equality lines gate on the NUMERIC value: a test
      * withheld by wooldid_sgdeg, wooldid_bootjnt or wooldid_rijnt is posted as missing, and
      * the string of a missing scalar is "." (non-empty), which printed a bare dot. Under
      * randinf() the label says the p-value is a randomization inference one; the analytic
      * and bootstrap labels are the plain ones
      local wdpl 0
      foreach item in `estimandlist' {
        if e(joint_`item'_allsgssame) < . {
          local ++wdpl
          if "`e(ri_method)'" == "" dis as result  "{p 0 4 2}p-value for joint test that all SGs have the same `item': {bind:`=strofreal(e(joint_`item'_allsgssame), "%5.3f")'}{p_end}"
          else dis as result  "{p 0 4 2}Randomization inference p-value for joint test that all SGs have the same `item': {bind:`=strofreal(e(joint_`item'_allsgssame), "%5.3f")'}{p_end}"
        }
        if e(joint_pre_`item'_allsgssame) < . {
          local ++wdpl
          if "`e(ri_method)'" == "" dis as result  "{p 0 4 2}p-value for joint test that all SGs have the same pre-treatment `item': {bind:`=strofreal(e(joint_pre_`item'_allsgssame), "%5.3f")'}{p_end}"
          else dis as result  "{p 0 4 2}Randomization inference p-value for joint test that all SGs have the same pre-treatment `item': {bind:`=strofreal(e(joint_pre_`item'_allsgssame), "%5.3f")'}{p_end}"
        }
      }
      if `wdpl' dis as result  " "
      local wdpla 0
      if "`contreat'" != "" {
        foreach item in `estimandlist' {
          local itemtext = subinstr("`item'","att","ame",.)
          if e(joint_`itemtext'_allsgssame) < . {
            local ++wdpla
            if "`e(ri_method)'" == "" dis as result  "{p 0 4 2}p-value for joint test that all SGs have the same `itemtext': {bind:`=strofreal(e(joint_`itemtext'_allsgssame), "%5.3f")'}{p_end}"
            else dis as result  "{p 0 4 2}Randomization inference p-value for joint test that all SGs have the same `itemtext': {bind:`=strofreal(e(joint_`itemtext'_allsgssame), "%5.3f")'}{p_end}"
          }
          if e(joint_pre_`itemtext'_allsgssame) < . {
            local ++wdpla
            if "`e(ri_method)'" == "" dis as result  "{p 0 4 2}p-value for joint test that all SGs have the same pre-treatment `itemtext': {bind:`=strofreal(e(joint_pre_`itemtext'_allsgssame), "%5.3f")'}{p_end}"
            else dis as result  "{p 0 4 2}Randomization inference p-value for joint test that all SGs have the same pre-treatment `itemtext': {bind:`=strofreal(e(joint_pre_`itemtext'_allsgssame), "%5.3f")'}{p_end}"
          }
        }
        if `wdpla' dis as result  " "
      }
    }
  }

  }
  * randomization-inference footer - existence-gated on e(ri_method), so replay reproduces it
  * and a store with no randomization-inference results prints nothing. At most two lines: the
  * enumeration statement under riexact and the failed-rerandomization count
  if "`part'" == "ri" {
    if "`e(ri_method)'" != "" {
      if "`e(ri_exact)'" == "1" dis as result "{p 0 4 2}Randomization inference conducted with all `=strtrim(string(e(ri_reps), "%20.0f"))' possible alternative assignments.{p_end}"
      if e(ri_failed) > 0 & e(ri_failed) < . dis as text "{p 0 4 2}Caution: `=strtrim(string(e(ri_failed), "%20.0f"))'/`=strtrim(string(e(ri_reps), "%20.0f"))' rerandomizations failed to estimate; randomization inference is based only on the successful rerandomizations.{p_end}"
      if "`e(ri_exact)'" == "1" | (e(ri_failed) > 0 & e(ri_failed) < .) dis as result " "
    }
  }


 if "`part'" == "boot" {
   * bootstrap footer (existence-gated: replay of non-bootstrap stores prints nothing): the
   * failed-replicate count, read from e() so replay reproduces it
   if "`e(boot_method)'" == "" exit
   if e(boot_failed) > 0 & e(boot_failed) < . dis as text "{p 0 4 2}Caution: `=strtrim(string(e(boot_failed), "%20.0f"))'/`=strtrim(string(e(boot_reps), "%20.0f"))' replicates failed to estimate; bootstrap inference is based only on the successful replicates.{p_end}"
   if e(boot_failed) > 0 & e(boot_failed) < . dis as result " "
 }

end

* ============================================================================
* The post-estimation collinearity screens: the dropped treated cohort-period dummy check
* (error 322, with its poisson separation branch), the interaction-drop caution, the
* continuous-treatment dose-slope screen, and the woolcontrols twin. They sit in
* their own program rather than inline in wooldid_worker to stay under the per-program
* compiled-size ceiling. the worker calls it at every safety() setting. si() carries the
* user's own safety() value: under an explicit safety(off) every screen here is skipped
* except the lattice within-piece refusal, which runs at every setting. sw() carries the
* working value: contreatwithin sets it to off, which skips the dropped-dummy scan and its
* error 322 while the dose-slope and woolcontrols screens still run. the three locals
* the dose-slope branch sets come back by c_local.
* Deliberately PLAIN (not rclass, not eclass): the screens read colnames e(b) of the
* still-active stage-1 model, and an rclass return would blank the caller's r(), which must
* survive this call untouched. `bvars' is recomputed here rather than passed, since colnames
* e(b) grows with the cohort-by-period cell count and could overflow a command line on
* high-cardinality i.
cap prog drop wooldid_ccscreen
prog def wooldid_ccscreen
version 16.0
  syntax , iv(name) tv(name) tf(name) wt(string) es(name) ifs(string asis) mint(real) ui(name) ut(name) [lat(string asis) ct(string) cc(string) ics(string) icn(string) icz(string) icv(string) wfe(string) wca(string) sw(string) si(string) VERbose POISson FASTnose latv(string) rm(string) pm(string)]
  * re-establish the worker's own names, which the screen body below uses
  local _i `iv'
  local _t `tv'
  local targetflag `tf'
  local w `wt'
  local esamp `es'
  local ifstatement `ifs'
  local min_t `mint'
  local i `ui'
  local t `ut'
  local lattice `lat'
  local contreat `ct'
  local interlist `ics'
  local woolcontrols `icn'
  * a hard ceiling on the cell count wooldid can run at, binding here and at the worker's own
  * earlier copy (which is reached first, so safety(off) does not avoid it). On Stata 19 MP with
  * set maxvar 5000, `local x : colnames M' on a 1 x 15,000 matrix whose names total 543,895
  * characters returns rc 0; at 20,000 such names it fails r(1000) and leaves the local empty
  * rather than truncating. The binding cap is the macro length limit Stata reports as 645,200
  * characters (it grows 129 characters per unit of set maxvar). At roughly 33 characters per
  * expanded i#t#targetflag name that is about 19,500 treated cell terms - reachable at, say,
  * 1,000 cohorts x 20 periods. The failure is a bare r(1000) raised after the expensive
  * regression, naming no wooldid concept
  local bvars: colnames e(b)
  local catastrophe 0
  local bigcatastrophe 0
  * the count of dropped slope terms the untreatedZero refusal below fires on, for its own
  * message: bigcatastrophe is shared with the verbose dropped-dummy path, which prints its own
  local wduzn 0
  * the polynomial order p, read off the dose terms of e(b) (the longest run of c.dose factors
  * in one term, omission markers folded), for the lattice piece rules below
  local wdcp 1
  if "`lattice'" != "" & "`contreat'" != "" {
    mata: st_local("wdcp", strofreal(wooldid_cpord("`contreat'")))
  }
  * "o." appears in e(b) colnames iff some term carries an omission flag (a dot only ever
  * follows a factor operator, and a token cannot straddle whitespace), so when it is
  * absent the loop below provably cannot fire -- skip the whole interpreted scan. it is
  * also skipped when the working safety value is off (contreatwithin with contreat())
  if strpos("`bvars'", "o.") != 0 & "`sw'" != "off" {
  tokenize `bvars'
  local maxwordcount = wordcount("`bvars'")
  * under untreatedZero with a lattice coded from 0, a dropped treated piece at level 0 (the
  * lattice's base) carries 0b. on its lattice factor alone; wd0b lets such a token through
  * the filter below to the dropped-piece test, and no further unless that test fires
  local wd0bl = ("`cc'" == "untreatedZero" & "`latv'" != "" & "`contreat'" != "")
  forval testbvar = 1(1)`maxwordcount' {
    local wd0b 0
    if `wd0bl' local wd0b = regexm("``testbvar''", "#0bo?\.`latv'$") & strpos(regexr("``testbvar''", "#0bo?\.`latv'$", ""), "0b.") == 0
    if strpos("``testbvar''", "o.") != 0   & (strpos("``testbvar''", "0b.") == 0 | `wd0b') & strpos("``testbvar''", "`_i'") != 0 & strpos("``testbvar''", "`_t'") != 0  & ( strpos("``testbvar''", "1o.`targetflag'") != 0 | strpos("``testbvar''", "1.`targetflag'") != 0)  {
      * the above triggers if and only if (a) the variable has an omission flag (and thus was dropped), and
      * (b) it contains _i, _t, and targetflag (and thus is associated with a main treatment effect), and
      * (c) targetflag (omitted or not) has a value of 1 (meaning it is supposed to correspond with a treatment effect), and
      * (d) base values of 0 are not present anywhere (meaning it is supposed to correspond with a treatment effect)
      * note that these conditions are required in combination since some nonsense cells can form with values like "treatflag = 1 for _i == 0 ", which can't occur in the data
      * note also that this doesn't always work very well for continuous treatments - it is really only high value for the regular non contreat items

      * below, we will test to confirm that there isnt just something weird going on w/ duplicative entries --
      * check that the variable minus the omitteds isn't present somewhere.
      * note that the white space below actually matters!
      local checkifpresent = subinstr("``testbvar''","o.",".",.)
      local checkifpresent = subinstr("`checkifpresent'"," ","",.)
      if strpos("`bvars'"," `checkifpresent' ") == 0 {
        * passing into this if means that the omitted object isn't just a duplicate of any actually existing object (which shouldn't usually happen anyway)
        * next, figure out exactly where the problem occurred
        * proceed only if there is serious reason to believe the coef should've existed

        * strip out the _i _t targetflag etc from the word as well as the hashes
        * what's left behind should be the values of _i and _t associated with the missing object
        foreach word in b. . `_i' `_t' `targetflag' {
          local checkifpresent = subinstr("`checkifpresent'","`word'","",.)
        }
        local checkifpresent = subinstr("`checkifpresent'","#"," ",.)
        local problem_i = word("`checkifpresent'",1)
        local problem_t = word("`checkifpresent'",2)
        * 2 remaining cases. wordcount = 3, in which case what we have is probably a dropped i-t dummy
        * or wordcount > 3, in which case we have something else, like a contreat interaction
        local wordcountproblem = wordcount("`checkifpresent'")

        * are there observations falling in the _i _t cell associated with the missing
        * coefficient? if not, this isn't a problem
        * note: this regrettably is a bit computationally intensive. Three things consume it:
        * the wordcount <= 3 dropped-dummy error, the display branch further down (gated on no
        * lattice or verbose, to keep it from spamming lattice runs), and the untreatedZero
        * refusal below, which is gated on untreatedZero alone. So the full-data pass is skipped
        * only where nothing can consume it: an interaction term (wordcount > 3), with a lattice
        * active, verbose off, and not untreatedZero - lattice drops are expected there, which
        * is what the display gate is for. The untreatedZero clause is what makes this pass run
        * on a lattice + untreatedZero run; that is the cost of letting the refusal out
        if `wordcountproblem' <= 3 | "`lattice'" == "" | "`verbose'" != "" | "`cc'" == "untreatedZero" {
        qui count if `_i' == `problem_i' & `_t' == `problem_t' & `targetflag' == 1 & `w' > 0 & `ifstatement'
        if r(N) > 0 {
          * if we proceeded to this point, then the omitted object has associated observations, so this is an actual problem!

          * under untreatedZero with a lattice the cell dummy is spelled as the cell's pieces
          * (cell#level, four parts), so a dropped piece dummy whose piece has rows is a dropped
          * treated dummy: it is handed to the dropped-dummy error below as a three-part name
          * would be. A piece the within-piece refusal further down owns (one dose value in a
          * cell whose dose varies, or a single nonzero value, or 2 to p values under
          * contreatpoly(p)) is left to that refusal, so its message does not change
          if `wordcountproblem' == 4 & "`cc'" == "untreatedZero" & "`latv'" != "" & "`contreat'" != "" {
            if regexm("``testbvar''", "#([0-9]+)[bno]*\.`latv'$") {
              local wdlev = regexs(1)
              local wdpc `_i' == `problem_i' & `_t' == `problem_t' & `targetflag' == 1 & `esamp' & `ifstatement' & `w' > 0
              qui sum `contreat' if `wdpc' & `latv' == `wdlev', meanonly
              local wdpn = r(N)
              tempname wdplo wdphi
              scalar `wdplo' = r(min)
              scalar `wdphi' = r(max)
              local wdpv = (r(min) < r(max)) + 1
              * the distinct values, counted up to p + 1 (held in scalars, at full precision)
              while `wdpv' <= `wdcp' & scalar(`wdplo') < scalar(`wdphi') {
                qui sum `contreat' if `wdpc' & `latv' == `wdlev' & `contreat' > scalar(`wdplo'), meanonly
                scalar `wdplo' = r(min)
                if scalar(`wdplo') < scalar(`wdphi') local ++wdpv
                else continue, break
              }
              qui sum `contreat' if `wdpc', meanonly
              if `wdpn' > 0 & (`wdpv' > `wdcp' | (r(min) == 0 & r(max) == 0)) local wordcountproblem 3
            }
          }
          if `wd0b' & `wordcountproblem' != 3 continue

          * under untreatedZero a dropped treated-cell slope is fatal rather than advisory:
          * every such term is cell-interacted, so a dropped slope means the within-cell ame
          * estimand is not identified.
          *
          * The refusal sits here rather than inside the display branch below, whose
          * `lattice == "" | verbose' gate exists only to stop a meaningless caution repeating
          * on lattice runs, where dropped interacted terms are routine. Inside that gate the
          * test would not run at all under any lattice() with verbose off, so a diagnostic
          * option would decide whether a run errored. The advisory keeps its gate below; the
          * refusal does not.
          *
          * `problem_t' is in internal _t units here, the same units the count on the line
          * above uses, so there is no conversion to relative horizons to get backwards.
          *
          * Which slopes: a dose slope, and a woolcontrols() cell slope too. `interlist'
          * holds the demeaned tempvars that actually enter the model, which is what the
          * dropped token carries; `woolcontrols' holds the user's raw names and would
          * not match. The #-terminated idiom keeps dose from matching dose2 while still
          * matching contreatpoly terms.
          *
          * And only in a live cell: the cell must carry a nonzero dose, so that the drop is a
          * rank failure rather than a structurally zero column. Without that test, honouring
          * untreatedZero - zero dose in the untreated periods - would itself be refused,
          * while breaking that premise would be allowed through.
          if `wordcountproblem' > 3 & "`cc'" == "untreatedZero" & "`contreat'" != "" {
            local wdd2live 0
            if strpos("``testbvar''#", "c.`contreat'#") != 0 | strpos("``testbvar''#", "co.`contreat'#") != 0 local wdd2live 1
            foreach wdd2ic of local interlist {
              if strpos("``testbvar''#", "c.`wdd2ic'#") != 0 | strpos("``testbvar''#", "co.`wdd2ic'#") != 0 {
                * a woolcontrols() cell slope whose x' holds a single value on the cell's
                * estimation rows is a structurally zero column (or a multiple of the cell's
                * own dummy), not a rank failure: it is not counted
                qui sum `wdd2ic' if `_i' == `problem_i' & `_t' == `problem_t' & `targetflag' == 1 & `esamp' & `ifstatement', meanonly
                if r(N) > 0 & r(min) != r(max) local wdd2live 1
              }
            }
            if `wdd2live' {
              qui count if `_i' == `problem_i' & `_t' == `problem_t' & `targetflag' == 1 & `contreat' != 0 & `esamp' & `ifstatement'
              if r(N) > 0 {
                local bigcatastrophe 1
                local ++wduzn
              }
            }
          }

          if `wordcountproblem' <= 3 {
            * UNIT CHANGE on this line: `problem_t' arrives in internal _t units (parsed
            * out of a coefficient name; 1-based, 0 = reference/never-treated) and leaves in
            * RELATIVE-HORIZON units, which is what the user-facing message prints. The
            * conversion is the package's load-bearing identity relyr = _t - min_t - 1, set
            * where _t is shifted positive so it can serve as a factor variable. The poisson
            * separation count below writes `+ `min_t' + 1' to undo it, because that count
            * runs against the _t variable still in memory. Getting the direction wrong
            * flips the diagnosis without any error
            local problem_t = `problem_t' - `min_t' - 1
            * under poisson an omitted cell dummy whose rows ppmlhdfe dropped is perfect separation,
            * not multicollinearity
            local wdsep 0
            if "`poisson'" != "" {
              qui count if `_i' == `problem_i' & `_t' == `problem_t' + `min_t' + 1 & `targetflag' == 1 & `esamp' & `ifstatement'
              local wdsep = r(N) == 0
            }
            * with woolcontrols() terms in absorb(), an absorbed slope collinear with a cell's
            * own rows takes the cell dummy with it, where as a regressor the slope would drop
            local wdcchint
            if "`wca'" == "1" local wdcchint "; with woolcontrols(), the noabsorb suboption may avoid this"
            if `wdsep' dis as error "{p 0 4 2}Error: ppmlhdfe dropped every observation of the treated i-t cell {bind:`i' == `problem_i'}, {bind:relative-`t' == `problem_t'}. Specify safety(off) to proceed anyway.{p_end}"
            else dis as error  "{p 0 4 2}Error: a treated cohort-period dummy coefficient was dropped for multicollinearity`wdcchint'.{p_end}"
            if "`verbose'" != "" dis as error  "{p 0 4 2}The specific problematic coefficient is: ``testbvar''{p_end}"
            if "`verbose'" != "" dis as error  "{p 0 4 2}For reference, _i is `_i', _t is `_t', and targetflag is `targetflag'.{p_end}"
            if !`wdsep' dis as error  "{p 0 4 2}The problem seems to be with the treatment dummy for {bind:`i' == `problem_i'}, {bind:relative-`t' == `problem_t'}.{p_end}"
            if !`wdsep' & "`contreat'" != "" dis as error  "{p 0 4 2}Specify contreatwithin if you have a continuous treatment intensity variable and wish to partial out any level effect of treatment when the treatment intensity is 0.{p_end}"
            dis as error  "{p 0 4 2}You can ignore this check if you specify safety(off), but be careful.{p_end}"
            dis as error  " "
            * verbose not specified triggers error here (rather than later after looping through them all )
            if "`verbose'" == "" exit 322
            local bigcatastrophe 1
          }
          * a dose slope in a cell whose dose is zero on every estimation row is a structurally
          * zero column, not a rank failure: nothing about the results is unidentified. The
          * ordinary case is the pre-treatment window of an event study when the dose is zero
          * before treatment (what untreatedZero asks for), so the advisory below stays silent
          * there. `problem_t' is still in internal _t units at this point
          local wdszero 0
          if `wordcountproblem' > 3 & "`contreat'" != "" {
            if strpos("``testbvar''#", "c.`contreat'#") != 0 | strpos("``testbvar''#", "co.`contreat'#") != 0 {
              qui count if `_i' == `problem_i' & `_t' == `problem_t' & `targetflag' == 1 & `contreat' != 0 & `esamp' & `ifstatement'
              if r(N) == 0 local wdszero 1
            }
          }
          * the same for a woolcontrols() cell slope: x' holding a single value on the cell's
          * estimation rows (x does not vary there) leaves a structurally zero column
          if `wordcountproblem' > 3 & ("`lattice'" == "" | "`verbose'" == "verbose") & `wdszero' == 0 {
            foreach wdd2ic of local interlist {
              if strpos("``testbvar''#", "c.`wdd2ic'#") != 0 | strpos("``testbvar''#", "co.`wdd2ic'#") != 0 {
                qui sum `wdd2ic' if `_i' == `problem_i' & `_t' == `problem_t' & `targetflag' == 1 & `esamp' & `ifstatement', meanonly
                if r(N) == 0 | r(min) == r(max) local wdszero 1
              }
            }
          }
          if `wordcountproblem' > 3  & ("`lattice'" == "" | "`verbose'" == "verbose") & `wdszero' == 0 {
            * > 3 implies we have more than _i, _t, and targetflag (the variable that is 1 for obs contributed to an estimate and 0 otherwise) forming the dropped variable
            * this implies it is not a main effect treatment dummy
            local problem_t = `problem_t' - `min_t' - 1
            if `catastrophe' == 0 wooldid_lead dis as text  "{p 0 4 2}Caution: a treatment period coefficient interacted with something (likely, a term implementing a continuous treatment variable or a woolcontrols() control) was dropped for multicollinearity.{p_end}"
            if `catastrophe' == 0 dis as text  "{p 0 4 2}This could imply your results are not identified, depending on exactly what was dropped.{p_end}"
            if `catastrophe' == 0 & "`verbose'" == "" dis as text  "{p 0 4 2}Re-estimate with option verbose for details on what was dropped.{p_end}"
            if "`verbose'" != "" dis as text " "
            if "`verbose'" != "" dis as text  "{p 0 4 2}The specific problematic coefficient is: ``testbvar''{p_end}"
            if "`verbose'" != "" dis as text  "{p 0 4 2}For reference, _i is `_i', _t is `_t', and targetflag is `targetflag'.{p_end}"
            if "`verbose'" != "" dis as text  "{p 0 4 2}Given we are looking at something with an _i _t (other items here) structure, the problem values of `i' and relative-`t' are `problem_i', `problem_t'.{p_end}"
            * this branch only counts and cautions; it refuses nothing. the untreatedZero refusal is
            * raised above, before this gate, precisely so that it does not inherit the
            * lattice/verbose condition on the caution.
            local catastrophe = `catastrophe' + 1
          }
        }
        }
      }
    }
  }
  }
  if `catastrophe' > 0 dis as text "{p 0 4 2}Note: the multicollinearity caution above was triggered `catastrophe' times total.{p_end}"
  * under verbose the dropped terms are already listed above, so the pointer to verbose is left out
  local wduzv = ("`verbose'" != "")
  if `wduzn' > 0 & `wduzv' == 0 dis as error "{p 0 4 2}Error: under contreatcontrols(untreatedZero), `wduzn' dose-slope or woolcontrols() slope term(s) of treated cohort-period cells with nonzero `contreat' were dropped for multicollinearity. Re-estimate with option verbose for details on what was dropped, or specify safety(off) to proceed anyway.{p_end}"
  if `wduzn' > 0 & `wduzv' == 1 dis as error "{p 0 4 2}Error: under contreatcontrols(untreatedZero), `wduzn' dose-slope or woolcontrols() slope term(s) of treated cohort-period cells with nonzero `contreat' were dropped for multicollinearity. Specify safety(off) to proceed anyway.{p_end}"
  if `bigcatastrophe' == 1 exit 322

  * the lattice within-piece refusal, run at every safety() setting: under lattice() the dose
  * enters as cell##bin##dose, so a treated cohort-period-by-lattice-bin piece whose rows carry
  * a single dose value has no slope of its own. Its slope term, or another bin's, drops for
  * collinearity, and the piece would take the slope of another bin of the same cell, which
  * the ame and the plotted bin effects would include; the run is refused with error 322
  * instead. The dropped token need not be the piece's own (a single-valued base-bin piece can
  * take bin 3's slope with bin 3's deviation dropped), so the count keys on the pieces in the
  * data, not on tokens, and a cell whose main slope is live does not clear its pieces. A piece
  * counts when it has rows in the estimation sample and a single dose value, and its cell
  * holds two or more dose values on the same rows (an empty piece borrows nothing; a piece
  * at dose zero is tagged separately below). A cell whose every piece holds one value
  * but whose dose varies across them has every dose slope dropped, and would otherwise enter
  * the ame at slope zero. A cell with one dose value is the case wooldid_dosecells owns (it
  * drops the cell, or keeps it under its two guards), so it does not count here. Under
  * untreatedZero wooldid_dosecells takes only the cells after onset whose dose is zero
  * throughout, and a single-valued piece can drop its piece
  * dummy and keep its slope, which then carries the piece's level and which the dropped-slope
  * refusal above cannot see; so there a piece counts whatever its cell holds. The data pass
  * runs only on a lattice run where some term was dropped, and the cell's range is read only
  * when some piece holds a single value. Observed run only
  if "`lattice'" != "" & "`latv'" != "" & "`contreat'" != "" & "`rm'" == "" & strpos("`bvars'", "o.") != 0 {
    tempvar ct2lo ct2hi ct2g
    qui gegen double `ct2lo' = min(`contreat') if `esamp' & `ifstatement' & `targetflag' == 1 & `w' > 0, by(`_i' `_t' `latv')
    qui gegen double `ct2hi' = max(`contreat') if `esamp' & `ifstatement' & `targetflag' == 1 & `w' > 0, by(`_i' `_t' `latv')
    qui gegen byte `ct2g' = tag(`_i' `_t' `latv') if `ct2lo' == `ct2hi' & `ct2hi' != 0 & `ct2hi' < .
    qui count if `ct2g' == 1
    local ct2n = r(N)
    if `ct2n' > 0 {
      if "`cc'" != "untreatedZero" {
        * the Mata helper's count is no longer used; it is still called, and its result
        * discarded, because its sort advances Stata's sort random-number state
        * (c(sortrngstate)) as it did before the count moved to the data, so later tied sorts
        * order rows as before
        tempvar ct2c
        qui gen double `ct2c' = `_i'*1000000 + `_t' if `ct2g' == 1
        mata: st_local("ct2junk", strofreal(wooldid_ct2count("`_i'", "`_t'", "`targetflag'", "`contreat'", "`ct2c'")))
        tempvar ct2clo ct2chi
        qui gegen double `ct2clo' = min(`contreat') if `esamp' & `ifstatement' & `targetflag' == 1 & `w' > 0, by(`_i' `_t')
        qui gegen double `ct2chi' = max(`contreat') if `esamp' & `ifstatement' & `targetflag' == 1 & `w' > 0, by(`_i' `_t')
        qui count if `ct2g' == 1 & `ct2clo' < `ct2chi'
        local ct2n = r(N)
      }
    }
    * a piece whose single dose value is zero has a zero dose column and no slope, yet the ame
    * gives its rows another bin's slope; it counts when its cell holds two or more dose
    * values on the same rows, under every contreatcontrols() form. A zero piece of a cell that
    * is zero throughout (a pre-treatment cell with the dose written as 0; after onset
    * wooldid_dosecells drops or refuses such a cell unless no cell after onset varies) stays
    * exempt. A
    * separate tag, so the helper call above fires exactly when it did, and the same three
    * tempvars, so no tempvar name is added
    cap drop `ct2g'
    qui gegen byte `ct2g' = tag(`_i' `_t' `latv') if `ct2lo' == 0 & `ct2hi' == 0
    qui count if `ct2g' == 1
    if r(N) > 0 {
      drop `ct2lo' `ct2hi'
      qui gegen double `ct2lo' = min(`contreat') if `esamp' & `ifstatement' & `targetflag' == 1 & `w' > 0, by(`_i' `_t')
      qui gegen double `ct2hi' = max(`contreat') if `esamp' & `ifstatement' & `targetflag' == 1 & `w' > 0, by(`_i' `_t')
      qui count if `ct2g' == 1 & `ct2lo' < `ct2hi'
      local ct2n = `ct2n' + r(N)
    }
    if `ct2n' > 0 {
      dis as error "{p 0 4 2}Error: `ct2n' treated cohort-period-by-lattice-bin piece(s) have no within-piece variation in `contreat'.{p_end}"
      exit 322
    }
    * under contreatpoly(p), p >= 2, a piece needs p + 1 distinct dose values for a polynomial
    * of its own: with 2 to p values a higher-order term drops and the piece takes another
    * bin's curvature, silently under a lattice. Same rule and same refusal as above, after it,
    * so a run with single-valued pieces keeps that message. p (wdcp) is read off e(b) at the
    * top, and the random state that breaks ties in a sort is put back after the data pass
    if `wdcp' >= 2 {
      local wdsrs = c(sortrngstate)
      tempvar ct2v ct2nv
      qui gegen byte `ct2v' = tag(`_i' `_t' `latv' `contreat') if `esamp' & `ifstatement' & `targetflag' == 1 & `w' > 0
      qui gegen double `ct2nv' = total(`ct2v') if `esamp' & `ifstatement' & `targetflag' == 1 & `w' > 0, by(`_i' `_t' `latv')
      cap drop `ct2g'
      qui gegen byte `ct2g' = tag(`_i' `_t' `latv') if `ct2nv' >= 2 & `ct2nv' <= `wdcp'
      qui count if `ct2g' == 1
      local ct2n = r(N)
      set sortrngstate `wdsrs'
      if `ct2n' > 0 {
        dis as error "{p 0 4 2}Error: `ct2n' treated cohort-period-by-lattice-bin piece(s) have fewer than `=`wdcp'+1' distinct values of `contreat', the minimum contreatpoly(`wdcp') needs.{p_end}"
        exit 322
      }
    }
    * the support check: every contreatcontrols() type but untreatedZero absorbs a dose
    * intercept and slope per lattice level, fitted on the rows outside the treated cells. A
    * level whose estimation rows all lie in treated cells has them fitted by its treated rows
    * alone, collinear with its treated pieces, so one of those pieces drops and the level's
    * dose effects are not identified. Refused unless safety(off), and not under
    * contreatwithin (the working safety is off there); the tie-breaking random state is put
    * back after the data pass
    if "`cc'" != "untreatedZero" & "`sw'" != "off" {
      local wdsrs = c(sortrngstate)
      tempvar ct3u ct3m ct3g
      qui gen byte `ct3u' = (`targetflag' == 0) if `esamp' & `ifstatement' & `w' > 0
      qui gegen byte `ct3m' = max(`ct3u'), by(`latv')
      qui gegen byte `ct3g' = tag(`latv') if `ct3u' == 0 & `ct3m' == 0
      qui count if `ct3g' == 1
      local ct3n = r(N)
      set sortrngstate `wdsrs'
      if `ct3n' > 0 {
        dis as error "{p 0 4 2}Error: `ct3n' level(s) of the lattice hold treated rows but no untreated rows, so their dose effects are not identified. Specify safety(off) to proceed anyway.{p_end}"
        exit 322
      }
    }
  }

  * when every treated-cell dose-slope term was dropped for multicollinearity (zero live
  * c.contreat treated terms while dropped ones exist, e.g. dose constant within each
  * cohort), the within-cell ame estimand is unidentified and the regression's ame entries
  * are exact structural zeros. name the refusal, void the ame block INCLUDING the point
  * estimates - unlike the scrub elsewhere, which keeps b, these zeros are fabricated - and
  * continue: the att side is untouched by construction. scoping on targetflag==1 exempts
  * untreatedZero's expected zero-dose reference periods by construction. it runs under
  * contreatwithin and on every observed run, fast mode included (the o. markers it reads
  * exist without standard errors), so a typed fastnose reports the ame as missing, as the
  * full run does. it is skipped under an explicit safety(off) and on a replication that
  * runs under fastnose.
  if "`contreat'" != "" & ("`fastnose'" == "" | "`rm'" == "") & "`si'" != "off" & strpos("`bvars'", "o.") != 0 {
    local amelive 0
    local amedrop 0
    foreach r6tok of local bvars {
      * omitted continuous interactions carry the co. marker (not a bare c. plus
      * o. elsewhere), so a dose term is c.<contreat> OR co.<contreat>
      if strpos("`r6tok'", "`_i'") != 0 & strpos("`r6tok'", "`_t'") != 0 & (strpos("`r6tok'", "1.`targetflag'") != 0 | strpos("`r6tok'", "1o.`targetflag'") != 0) & (strpos("`r6tok'#", "c.`contreat'#") != 0 | strpos("`r6tok'#", "co.`contreat'#") != 0) {
        if strpos("`r6tok'", "o.") == 0 local ++amelive
        else local ++amedrop
      }
    }
    if `amelive' == 0 & `amedrop' > 0 {
      wooldid_lead dis as text "{p 0 4 2}Caution: every treated cohort-period dose-slope term for the continuous treatment variable `contreat' was dropped.{p_end}"
      c_local amevoid 1
      c_local amescrub 1
      c_local amescrublo 1
    }
  }
  * woolcontrols() twin of the screen above: when no cohort-period cell holds within-cell
  * variation in a control, the control's cell slopes are all zero and silently do nothing.
  * icz() hands in the controls found without within-cell variation when the terms were built,
  * a test on the data that reads the same in every layout (absorbed cell slopes carry no e(b)
  * name). Under noabsorb icv() hands in each control's slope copy, for the counts of i-by-x
  * and t-by-x slopes the engine could not estimate, on the observed run only. Unlike the
  * screen above it reads no standard error, so it runs under fastnose too; it is skipped
  * under safety(off). A replication (run quietly) reaches only the inert-control line
  if "`rm'" != "" local icv
  if "`woolcontrols'" != "" & "`si'" != "off" & "`icz'`icv'" != "" wooldid_icscreen , zero(`icz') slp(`icv') cn(`woolcontrols') ui(`i') ut(`t') es(`esamp') wt(`w') fe(`wfe')
end

* ============================================================================
* Relative-time construction on the POOLED-reference branch: the usable-window screens,
* the estimation-sample narrowing, and the birth of the relative period variable and the
* pooled cohort identifier. Split out of wooldid_worker to stay under the per-program
* compiled-size ceiling; the esfixedbaseperiod twin stays inline.
* `_t', `_i', `ifvar' and `ttre' are the CALLER's tempvars, passed by name and mutated in
* place - a tempvar created here would die on return. Plain program: it reads no r() or
* e() and posts none.
cap prog drop wooldid_reltime
prog def wooldid_reltime
version 16.0
  * the two window integers sit in the OPTIONAL list: Stata rejects a default value on
  * a REQUIRED option (r(197) at the syntax line), and the caller always supplies them
  syntax , ivar(name) tvar(name) ttrevar(name) ifv(name) relt(name) relid(name) ifs(string asis) [epre(integer 0) epost(integer 0) tt(string) sfty(string) ct(string) cw(string)]
  * re-establish the worker's own names, which the body below uses
  local i `ivar'
  local t `tvar'
  local ttre `ttrevar'
  local ifvar `ifv'
  local _t `relt'
  local _i `relid'
  local esprelength `epre'
  local espostlength `epost'
  local ifstatement `ifs'
  local timetrends `tt'
  local safety `sfty'
  local contreat `ct'
  local contreatwithin `cw'

  *  calculate the minimum time unit observed w/in the sample for each unit i
  * make a variable to drop all i where we see no pre period
  tempvar mint

  qui gegen `mint' = min(`t') if `ifstatement', by(`i')


  * if requesting time trends, figuring the 2nd from the minimum time unit observed for each i
  if "`timetrends'" == "timetrends" {
    tempvar mintp1
    tempvar tp1
    qui gen double `tp1' = `t' if `t' != `mint'
    qui gegen `mintp1' = min(`tp1' ) if `ifstatement' , by(`i')
    qui drop `tp1'
  }

  * drop cohorts which do not have a pre-treatment period (or 2 such periods if using time trends)
  * the drop is unit-level by construction (gegen max by i): with a within-unit-varying ttre
  * (reachable only under safety(off); the onset-constancy screen forbids it otherwise) a
  * row-level form could remove a surviving unit's t==mint rows, leaving the per-unit
  * mint/mintp1 below stale and the reference-forcing clauses targeting a period that no longer
  * exists - a silent collinearity route (dropped treated dummies, biased estimates)
  tempvar nopre
  if "`timetrends'" == "" qui gegen byte `nopre' = max(`ttre' <= `mint') if `ifstatement', by(`i')
  if "`timetrends'" == "timetrends" qui gegen byte `nopre' = max(`ttre' <= `mintp1') if `ifstatement', by(`i')
  qui replace `ifvar' = 0 if `nopre' == 1
  qui drop `nopre'
  qui replace `ttre' = . if `ifvar' == 0
  * invariant guard: recompute mint/mintp1 on the post-drop sample. with the unit-level
  * drop above this is a provable no-op (drops remove whole units, so surviving units'
  * first periods are unchanged); it stays as insurance that the reference-forcing
  * clauses below can never target a period absent from the surviving sample
  qui drop `mint'
  qui gegen `mint' = min(`t') if `ifstatement', by(`i')
  if "`timetrends'" == "timetrends" {
    tempvar tp1g
    qui drop `mintp1'
    qui gen double `tp1g' = `t' if `t' != `mint'
    qui gegen `mintp1' = min(`tp1g') if `ifstatement', by(`i')
    qui drop `tp1g'
  }


  * construct _t, which contains dummies for treatment periods of interest - it will be specified in terms of relative periods
  * _t is born as a relative period variable, which we missing out for relyrs before the event study prelength and for the very first observation we have for everyone
  * note that if the first observation for a unit is a period for which treatment effects are requested, this observation still ends up being the reference period
  * this creates much mischief in interpreting event study results when it happens and using the fixed base period approach should be used when this is relevant
  * the third replace statement just insures that the minimum value is always 1; the 4th 0s the missings

  qui gen `_t' = `t' - `ttre' if `ifstatement'

  if "`timetrends'" == "" {
    * the caution branch runs whenever a pre-treatment horizon is requested at all - esprelength(1)
    * is the smallest case it exists for
    if "`safety'" == "off" | `esprelength' == 0 {
      qui replace `_t' = . if `_t' < -`esprelength'  | `t' == `mint'
    }
    else{
      qui replace `_t' = . if `_t' < -`esprelength'
      cap assert `_t' == . if  `t' == `mint' &  `ifstatement'
      if _rc != 0 {
        qui replace `_t' = . if `t' == `mint'
        wooldid_lead dis as text "{p 0 4 2}Caution: reference period for some units forced (for want of panel length) to include time period for which treatment effects were requested.{p_end}"
        dis as text "{p 0 4 2}This does not break estimation, but event study estimates can carry counterintuitive meanings and reflect effect levels by cohort.{p_end}"
        dis as text "{p 0 4 2}Recommendation: use option esfixedbaseperiod to change estimation approach to using a specific time period relative to treatment as your reference period.{p_end}"
        * If this condition triggers, event study coefficients are very difficult to interpret
      }
    }
  }
  else{
    * if using timetrends, never use the 2nd observation either - dont just always skip the first!
    * the caution branch runs whenever a pre-treatment horizon is requested at all - esprelength(1)
    * is the smallest case it exists for
    if "`safety'" == "off" | `esprelength' == 0 {
      qui replace `_t' = . if `_t' < -`esprelength'  | `t' <= `mintp1'
    }
    else{
      qui replace `_t' = . if `_t' < -`esprelength'
      cap assert `_t' == . if  `t' <= `mintp1' &  `ifstatement'
      if _rc != 0 {
        qui replace `_t' = . if `t' <= `mintp1'
        wooldid_lead dis as text "{p 0 4 2}Caution: reference period for some units forced (for want of panel length) to include time period for which treatment effects were requested.{p_end}"
        dis as text "{p 0 4 2}This does not break estimation, but event study estimates can carry counterintuitive meanings and reflect effect levels by cohort.{p_end}"
        dis as text "{p 0 4 2}Recommendation: use option esfixedbaseperiod to change estimation approach to using a specific time period relative to treatment as your reference period.{p_end}"
      }
    }
    qui drop `mintp1'
  }


  * update _t and ttre
  qui replace `_t' = . if `ifvar' == 0
  qui replace `ttre'  = . if `ifvar' == 0

  * produce a check that each _t interaction will be estimable in that there is an untreated cohort for it
  * note that you can have periods with only treated units in them in the pre period provided they are periods pooled into an pooled reference period
  * allowing for the above is why we use _t instead of ttre here like in the ensuing section
  * do not apply test if not using a purely untreated control group (contreatwithin case)
  if "`contreatwithin'" == "" {
    tempvar controlcheck
    tempvar controlcheck2
    qui gen `controlcheck' = `_t' ==. & `ifstatement'
    qui gegen `controlcheck2' = max(`controlcheck') if `ifstatement' , by(`t')
    qui replace `ifvar'  = 0 if `controlcheck2' == 0

    * update _t and ttre
    qui replace `_t' = . if `ifvar' == 0
    qui replace `ttre'  = . if `ifvar' == 0

    if "`safety'" != "off"  {
      cap assert `controlcheck2' != 0
      if _rc != 0 {
        wooldid_lead dis as text "{p 0 4 2}Caution: estimability checks found time periods exist in sample without a control unit, causing them to be dropped.{p_end}"
        if "`contreat'" != "" dis as text "{p 0 4 2}If intending to only use within treated-cohorts variation in your continuous treatment variable, specify option contreatwithin to prevent these time periods from being dropped.{p_end}"
      }
    }
    qui drop `controlcheck' `controlcheck2'
  }

  *get min viable _t and max; set up relative period variable to have no negative values
  qui gstats sum `_t' if `ifstatement', meanonly
  * min_t counts the realized pre-treatment horizons; when no treated unit is observed at or
  * before its onset (an onset-period gap, or an onset off the panel's time grid) r(min) is
  * positive and abs() would invent a pre-window that nothing realizes
  local min_t = max(0, -r(min))
  local max_t = r(max) + 1
  qui replace `_t' = `_t' + `min_t' + 1
  qui replace `_t' = 0 if `_t' == . & `ifstatement'

  * check that some cohort has a post period and that some has a pre-period
  cap assert `max_t' > 0 & `max_t' < .
  if _rc != 0 {
    dis as error  "{p 0 4 2}Error: cannot find at least one of a treated time period for any treated units or sufficient untreated periods for treated units.{p_end}"
    exit 459
  }
  * produce modified identifiers _i
  * _i is unit identifiers that are positive integers if i is ever treated in sample and 0 otherwise
  qui gen double `_i' = `i' if  `_t' > 0 & `_t' < . & `ifstatement'
  qui replace `_i' = 0 if `_i' == . & `ifstatement'

  local espl = min(`max_t',`espostlength')
  local espre = `min_t'
  drop `mint'
  * end data setup work in the case not using relyr = -1 as a fixed base period
  c_local min_t `min_t'
  c_local max_t `max_t'
  c_local espl `espl'
  c_local espre `espre'
end

* ============================================================================
* woolcontrols(): the Wooldridge (2021) covariate terms. For each control x the model gets
*   (a) i-by-x slopes on wooldid's cohort variable i, every level;
*   (b) t-by-x slopes on the raw x;
*   (c) on every non-reference cohort-period cell (the cells keyed on 1.targetflag), a slope on
*       x', x less its weighted mean within the (_i, _t) cell, 0 on every other row. A control
*       that varies within no such cell (x' is 0 on every row) gets no (c) slopes in any layout.
* The weights are the regression weights, so on the bootstrap count and bayes legs they carry
* the replication's resample. A cell's weighted mean of x' is zero on the de-meaning sample,
* so each cell coefficient is the cell's average effect, and margins, where it switches the (c)
* slopes with the treatment, reads tau + delta*x' row by row: the cell average, or a
* subgroup's part of the cell at that part's mean of x. x' is written as exactly 0 in a cell
* where x does not vary: sum(w*x)/sum(w) is not x to the last bit (3 x 0.1 / 3), and the residue
* on a one-row cell would enter as a column collinear with that cell's dummy.
* The three layouts (mode()):
*   full       the default: (a), (b) and (c) are absorbed and only the cell dummies are switched;
*   fallback   (a) and (b) are absorbed and (c) are regressors (`interinject'), switched by
*              margins: the worker takes it when a read covers part of a cell;
*   noabsorb   nothing is absorbed: (c), then (b), then (a) on a double copy of x, every
*              level of i and every period (`woolslp'). The worker enters them after the cell
*              dummies and controls(), so that the collinearity between the two slope sets
*              costs an i slope, never a cell dummy or a period slope: with a treated i whose
*              own slope its untreated rows cannot fit (one untreated row), an i slope listed
*              before the period slopes takes a period slope with it and moves the cell
*              coefficients. A period slope the untreated rows cannot fit is still dropped.
*              Nothing is left out here: the engine drops whatever is collinear, and
*              wooldid_icscreen counts the i and t slopes it could not estimate.
* In the absorbed layouts a redundant set is left out of absorb(), which changes only
* reghdfe's parameter count: (b) when x is constant within every period (the period effects
* span it), (a) when x is constant within every i (the i effects span it).
* Absorbed, (a) replaces the plain i effects as i.i##c.x and (b) the plain t effects as
* i.t##c.z, z being x set to 0 in the first period in which x varies. reghdfe's
* degrees-of-freedom count treats a level whose slope is constant as redundant when the factor
* carries its intercept, which catches an i (or a t) within which x does not vary, and the
* zeroed period removes the one redundancy between the i slopes and the t slopes (both sum to
* x) that it cannot see. When (b) is left out, that redundancy lies between the i slopes and
* the period effects instead, so (a) is entered on z, x set to 0 in the first i within which x
* varies. The standard errors then match noabsorb's, where the engine drops the redundant
* regressor itself. An fe() variable that spans x's i slopes takes them out of absorb() for the
* same reason (below). The absorbed (c) slopes sit on a cell factor (cid()) in which
* every cell where no control varies shares level 0 with the reference rows: their x' is 0
* there, so the column space is the same, and a one-row cell, a factor level of its own,
* would otherwise be dropped from the sample as a singleton; the reference rows are spread over
* the factor's levels for the same reason (below). The terms come back as
* `interinject' and `woolslp' (regressors), `woolabs' (the i and t terms, in place of i.i i.t)
* and `woolabsc' (the absorbed cell slopes); `interlist' is the x' variables in the user's
* order and `woolzero' the controls with no within-cell variation (the inertness caution).
* With es(), after the first fit: when e(sample) lost some rows of a cell that keeps others,
* x' is de-meaned again on the rows of e(sample) and wcrefit comes back 1 (the worker then
* refits once on e(sample)), else 0 and nothing changes. Only the x' values move: the shift is
* constant within a cell, so the fit's column space, its singletons and its separation are
* unchanged, and the cell factor keeps its levels (a level of it in e(sample) has at least two
* rows, else it would have been pruned). The worker passes every name in; the variables are
* its tempvars, so they live until the regression and margins have run
cap prog drop wooldid_woolc
prog def wooldid_woolc
version 16.0
  syntax , iv(name) tv(name) tf(name) wt(string) ifs(string asis) ui(name) ut(name) xv(varlist numeric) xp(string) xz(string) cid(name) [mode(string) es(string) fe(string)]
  local wccell `ifs' & `tf' == 1
  if "`es'" != "" {
    tempvar wchas
    qui gegen byte `wchas' = max(`es') if `wccell', by(`iv' `tv')
    qui count if `wccell' & `es' == 0 & `wchas' == 1
    c_local wcrefit = (r(N) > 0)
    if r(N) == 0 exit
    qui drop `wchas'
    local wccell `wccell' & `es' == 1
  }
  tempvar wcden wcnum wclo wchi
  qui gegen double `wcden' = sum(`wt') if `wccell', by(`iv' `tv')
  local k 0
  local wclive
  local wczero
  * the slope variables of (b) and (a), and the controls (a) is built from, word for word
  local wctl
  local wcil
  local wcxa
  foreach x of local xv {
    local ++k
    local p : word `k' of `xp'
    local z : word `k' of `xz'
    qui gegen double `wcnum' = sum((`wt') * (`x')) if `wccell', by(`iv' `tv')
    qui gegen double `wclo' = min(`x') if `wccell', by(`iv' `tv')
    qui gegen double `wchi' = max(`x') if `wccell', by(`iv' `tv')
    cap drop `p'
    qui gen double `p' = 0
    qui replace `p' = `x' - `wcnum' / `wcden' if `wccell' & `wclo' != `wchi'
    qui drop `wcnum' `wclo' `wchi'
    qui count if `p' != 0 & `wccell'
    if r(N) > 0 local wclive `wclive' `p'
    else local wczero `wczero' `x'
    if "`es'" != "" continue
    qui gen double `z' = `x'
    * noabsorb: every control's t and i slopes, on the copy z
    if "`mode'" == "noabsorb" {
      local wctl `wctl' `z'
      local wcil `wcil' `z'
      continue
    }
    * the first period and the first i within which x varies (missing: none)
    foreach g in t i {
      qui gegen double `wclo' = min(`x') if `ifs', by(`u`g'')
      qui gegen double `wchi' = max(`x') if `ifs', by(`u`g'')
      qui sum `u`g'' if `ifs' & `wclo' < `wchi', meanonly
      local wc`g'0 = cond(r(N) > 0, r(min), .)
      qui drop `wclo' `wchi'
    }
    if `wct0' < . {
      local wctl `wctl' `z'
      qui replace `z' = 0 if `ut' == `wct0'
    }
    if `wci0' < . {
      local wcxa `wcxa' `x'
      if `wct0' < . local wcil `wcil' `x'
      else {
        local wcil `wcil' `z'
        qui replace `z' = 0 if `ui' == `wci0'
      }
    }
  }
  c_local woolzero `wczero'
  if "`es'" != "" exit
  c_local interlist `xp'
  * the cell slopes are built from the live x' only: an inert control's x' is 0 on every row,
  * so its cell slopes would be all-zero columns that the engine drops
  local wcin
  if "`wclive'" != "" local wcin i.`iv'#i.`tv'#1.`tf'#c.(`wclive')
  if "`mode'" == "noabsorb" {
    c_local woolslp `wcin' i.`ut'#c.(`wctl') i.`ui'#c.(`wcil')
    exit
  }
  * an fe() variable within whose levels both i and x are constant (fe(unit) with a
  * time-constant x) spans x's i slopes, which as regressors the engine would drop and absorbed
  * reghdfe would count: those slopes are left out of absorb(), which keeps the column space
  foreach f of local fe {
    local f = regexr("`f'", "^i\.", "")
    cap confirm variable `f', exact
    if _rc continue
    qui gegen double `wclo' = min(`ui') if `ifs', by(`f')
    qui gegen double `wchi' = max(`ui') if `ifs', by(`f')
    qui count if `ifs' & `wclo' != `wchi'
    local wcn = r(N)
    qui drop `wclo' `wchi'
    if `wcn' > 0 continue
    * the kept controls and their slope variables are rebuilt into new lists, which the loop
    * does not read: foreach of local reads the list as the loop body edits it
    local wcxk
    local wcik
    local j 0
    foreach x of local wcxa {
      local ++j
      qui gegen double `wclo' = min(`x') if `ifs', by(`f')
      qui gegen double `wchi' = max(`x') if `ifs', by(`f')
      qui count if `ifs' & `wclo' != `wchi'
      local wcn = r(N)
      qui drop `wclo' `wchi'
      if `wcn' == 0 continue
      local wcxk `wcxk' `x'
      local wcik `wcik' `: word `j' of `wcil''
    }
    local wcxa `wcxk'
    local wcil `wcik'
  }
  local wcs i.`ui'
  if "`wcil'" != "" local wcs i.`ui'##c.(`wcil')
  if "`wctl'" != "" c_local woolabs `wcs' i.`ut'##c.(`wctl')
  else c_local woolabs `wcs' i.`ut'
  if "`mode'" == "fallback" {
    c_local interinject `wcin'
    exit
  }
  if "`wclive'" == "" exit
  tempvar wcany
  qui gen byte `wcany' = 0
  foreach p of local wclive {
    qui replace `wcany' = 1 if `p' != 0 & `wccell'
  }
  qui gegen byte `wchi' = max(`wcany') if `wccell', by(`iv' `tv')
  qui gegen double `cid' = group(`iv' `tv') if `wccell' & `wchi' == 1
  qui sum `cid', meanonly
  local wcK = r(max)
  * the reference rows (x' = 0 there) are dealt out over the levels 0..K, so that a cell's level
  * keeps rows when the other fixed effects prune the cell itself down to one row: as a level
  * of its own that row would be pruned too, and the cell would leave the sample without a
  * trace (the refit then de-means the surviving row to x' = 0)
  tempvar wcg
  qui gen double `wcg' = sum(`ifs' & `tf' == 0)
  qui replace `cid' = mod(`wcg' - 1, `wcK' + 1) if `ifs' & `tf' == 0
  qui replace `cid' = 0 if `cid' >= .
  c_local woolabsc i.`cid'#c.(`wclive')
end

* ============================================================================
* Subgroup-domain validation and the realized subgroup list: the integrality and
* within-unit-constancy screens, the split-unit allowance under safety(off), the
* name-length caution, and glevelsof over the treated estimation rows. Split out of
* wooldid_worker to stay under the per-program compiled-size ceiling; the caller keeps the
* gate, so a run without subgroups() never enters. Plain program, NOT rclass: glevelsof's
* r() residue is left standing for the caller. The worker needs back `sglist' and, under
* woolcontrols(), `wcsplit'.
cap prog drop wooldid_sgdom
prog def wooldid_sgdom
version 16.0
  syntax , sg(name) ivar(name) tvar(name) ttrevar(name) ifs(string asis) [si(string) relt(name) rm(string) MAKECfxplotsbysg wcs(string)]
  * re-establish the worker's own names, which the body below uses
  local subgroups `sg'
  local i `ivar'
  local t `tvar'
  local ttre `ttrevar'
  local ifstatement `ifs'
  local safetyinput `si'
  * negative-value screen. domain =
  * in-sample rows (ifstatement folds the deterministic markout, curing false
  * rejections on e.g. missing-outcome rows) of units with a nonmissing internal
  * onset - both pre- and post-onset rows, because the SG pre-trend margins consume
  * pre-onset rows too; strictly looser than the raw-if domain (never-treated,
  * marked-out, and out-of-window-onset rows tolerated; nothing rejected that it accepts).
  * placed before the sglist screens so negative values error first and never enter
  * sglist. the integer screen below keeps its own t >= ttre domain
  if "`rm'" != "1" {
    cap assert `subgroups' >= 0 | `subgroups' >= . if `ifstatement' & `ttre' < .
    if _rc != 0 {
      dis as error "{p 0 4 2}Error: the subgroup variable contains negative values.{p_end}"
      exit 411
    }
  }
  qui glevelsof(`subgroups') if `ifstatement' & `t' >= `ttre' , clean local(sglist)
  if wordcount("`sglist'") == 0 {
    dis as error  "{p 0 4 2}Error: the subgroup variable contains only missing values within the treatment period.{p_end}"
    exit 459
  }
  * subgroup values reaching the treated estimation sample must be integer-valued: a non-integer
  * value yields an sglist token like 1.5 that later crashes the naming machinery (locals,
  * matrices, ereturns named ..._s1.5) with an unexplained r(198). the check deliberately uses
  * the levelsof domain above, so values appearing only outside it (never-treated units, screened
  * observations) stay tolerated exactly as before, and missing values pass (int(.) == .)
  if "`rm'" != "1" {
    cap assert `subgroups' == int(`subgroups') if `ifstatement' & `t' >= `ttre'
    if _rc != 0 {
      dis as error "{p 0 4 2}Error: the subgroup variable contains non-integer values; it should take only non-negative integers and missing values.{p_end}"
      exit 411
    }
  }
  * subgroup containment. sg never enters the regression - the unit-by-period cell
  * coefficients are shared by every subgroup a unit touches. sg varying WITHIN a unit-period
  * cell therefore makes by-subgroup contrasts structurally unable to reflect within-cell
  * heterogeneity (each subgroup only reweights the same pooled cell effects; contrasts can
  * come back identical under strong true heterogeneity) -> error. sg varying within a unit
  * only ACROSS periods leaves by-sg att/att_it correct (row-weighted) but makes
  * att_i/att_itime weight a straddling unit by its weight share rather than equally ->
  * caution. domains: missing sg rows belong to no subgroup by design and never-treated
  * units never enter any sg subpop, so both are excluded (cond() folds extended missings).
  * this screen and the split-unit screen below run on the observed run only, not in
  * replication mode (`rm'), like the partial-labelling screen further down and the worker's
  * onset and maxvar screens: a replication is read for its coefficients, and it cannot newly
  * trip either one. the bootstrap reweights or duplicates the observed rows, and its re-id
  * leg rebuilds `i' finer than the original, so every replication cell and unit nests in a
  * screened one. under randinf() wooldid_rictl has already run both screens over every
  * design unit, never-treated ones included, and neither is lifted by safety(off) there
  * (off randinf(), safety(off) skips this within-cell screen and admits a split unit with
  * the caution below); randinf() with clusters inside cohorts, under which the
  * replications rebuild `i', is refused with subgroups().
  * skipping them saves up to four gegen passes per replication
  if "`safetyinput'" != "off" & "`rm'" != "1" {
    tempvar f13sgitmin f13sgitmax
    qui gegen double `f13sgitmin' = min(cond(`subgroups' >= ., ., `subgroups')) if `ifstatement' & `ttre' != ., by(`i' `t')
    qui gegen double `f13sgitmax' = max(cond(`subgroups' >= ., ., `subgroups')) if `ifstatement' & `ttre' != ., by(`i' `t')
    cap assert `f13sgitmin' == `f13sgitmax' if `ifstatement' & `ttre' != .
    if _rc != 0 {
      dis as error "{p 0 4 2}Error: the subgroup variable varies within i. To ignore this error, specify safety(off).{p_end}"
      exit 459
    }
    qui drop `f13sgitmin' `f13sgitmax'
  }
  * a unit split across multiple subgroups over time (subgroup varies within i across periods)
  * is refused under default safety - a unit cannot belong to more than one subgroup, and the
  * share-weighted fallback deserves an explicit opt-in. under safety(off) the run proceeds with
  * share weighting and a caution; the check itself runs regardless of the safety setting, but
  * not in replication mode (see the within-cell screen above). the error opens with the
  * sentence wooldid_rictl's all-units split-unit refusal prints
  if "`rm'" != "1" {
    tempvar f13sgimin f13sgimax
    qui gegen double `f13sgimin' = min(cond(`subgroups' >= ., ., `subgroups')) if `ifstatement' & `ttre' != ., by(`i')
    qui gegen double `f13sgimax' = max(cond(`subgroups' >= ., ., `subgroups')) if `ifstatement' & `ttre' != ., by(`i')
    cap assert `f13sgimin' == `f13sgimax' if `ifstatement' & `ttre' != .
    if _rc != 0 {
      if "`safetyinput'" != "off" {
        dis as error "{p 0 4 2}Error: some cohorts of the i variable take on multiple subgroup variable levels. To ignore this error, specify safety(off).{p_end}"
        exit 459
      }
      else wooldid_lead dis as text "{p 0 4 2}Caution: the subgroup variable `subgroups' splits some units of `i' across multiple subgroups over time. This probably will produce invalid results.{p_end}"
    }
  }
  * ---- partial labelling ----
  * Both subgroup screens above fold missing through cond(sg >= ., ., sg), and gegen's min/max
  * then ignore it, so a unit labelled on some of its in-sample rows and missing on the rest has
  * min == max and passes both. It must not. sg only selects the margins subpop, but w_att_i /
  * w_att_it / w_att_itime carry denominators (w_per_i, w_per_it, t_per_i) built at the weights
  * block over the whole estimation sample, and margins renormalises within the subpop. A unit
  * whose labelled rows carry share s of its weight therefore enters its own subgroup with total
  * weight s rather than 1 - the same distortion the split-unit screen above refuses, reached by
  * a different route. Because w_per_i is grouped by (posttreatment, i), a label missing only on
  * pre-treatment rows leaves main:att_i exact while share-weighting pretreatment:att_i,
  * pretreatment:att_itime and the pre-trend event-study rows, so one unit can carry two
  * different weights in one printed table.
  *
  * Domain. The screen reads `_t', the relative-period variable, not `ttre' != . and not a
  * t >= ttre - esprelength window. The window form re-opens a silent wrong number: under
  * esfixedbaseperiod `_t' is never missing-ed for `_t' < -esprelength, so rows outside the
  * requested window still carry treatment dummies and still reach the weights. `_t' != 0 is
  * exactly "this row carries a treatment dummy", which is the set the estimand weights are
  * built from. Residual admission, stated deliberately: a label missing only on rows with
  * `_t' == 0 is admitted - the esfixedbaseperiod reference row and the pooled reference rows
  * carry no dummy, so a missing label there cannot reach the weights.
  *
  * `f13sgimin' is reused, so this adds no gegen: one assert pass, no sort, no temporary. It is
  * missing exactly when the unit has no labelled in-domain row, so a wholly unlabelled unit
  * still passes and the help's "observations with missing subgroup values belong to no
  * subgroup" keeps the meaning it was written for.
  *
  * Gated on replication mode like the onset screen: a replication that rebuilds `i'
  * (randinf() with clusters inside cohorts) can pool a labelled unit with a wholly unlabelled one into one rebuilt
  * `i', which is a resampling artefact rather than something the user should be told about.
  * The observed run's screen is the one that matters, and this way the assert costs nothing
  * per replication under reps(999)
  if "`rm'" != "1" {
    cap assert `subgroups' < . if `ifstatement' & `relt' != 0 & `f13sgimin' < .
    if _rc != 0 {
      qui count if `ifstatement' & `relt' != 0 & `f13sgimin' < . & `subgroups' >= .
      local f13pmn = r(N)
      if "`safetyinput'" != "off" {
        dis as error "{p 0 4 2}Error: the subgroup variable `subgroups' is missing for some in-sample row(s) of treated units of `i' that carry a subgroup value on their other rows. This plausibly is an error, and is not compatible with non-att estimands. Specify safety(off) to proceed anyway.{p_end}"
        exit 459
      }
      else wooldid_lead dis as text "{p 0 4 2}Caution: treated cohorts of `i' are partially assigned to subgroups; the subgroup variable `subgroups' is missing on `f13pmn' in-sample row(s) of cohorts which have at least some observations assigned a subgroup value.{p_end}"
    }
  }
  if "`rm'" != "1" qui drop `f13sgimin' `f13sgimax'
  * woolcontrols() absorbs the cell slopes by default, so a subgroup read over part of a
  * non-reference cohort-period cell would take the whole cell's effect. A subgroup splits such a
  * cell when it varies within the cell's rows (a row with a missing subgroup counts as a value of
  * its own); wcsplit then comes back 1 and the worker keeps the cell slopes as regressors. Under
  * default safety the within-cell screen above has already refused this (and under randinf()
  * wooldid_rictl refuses any subgroup varying within i), so it is reached under safety(off).
  * Every run checks its own rows, replications included
  if "`wcs'" == "1" {
    tempvar wfalo wfahi
    qui gegen double `wfalo' = min(cond(`subgroups' >= ., -8.9884656743115785e+307, `subgroups')) if `ifstatement' & `relt' > 0 & `relt' < ., by(`i' `relt')
    qui gegen double `wfahi' = max(cond(`subgroups' >= ., -8.9884656743115785e+307, `subgroups')) if `ifstatement' & `relt' > 0 & `relt' < ., by(`i' `relt')
    cap assert `wfalo' == `wfahi' if `ifstatement' & `relt' > 0 & `relt' < .
    if _rc != 0 c_local wcsplit 1
    qui drop `wfalo' `wfahi'
  }
  * long subgroup values overflow stata's 31/32-character name limits when embedded in
  * constructed local/matrix/rowname/graph/e() names (the worst prefixes reach 24-25
  * characters: the makecfxplotsbysg tempnames and the
  * pooled pretreatment_SG<value>_att_itime rownames both crash at 8-digit values; the
  * bysg tempnames also embed the relative year, so with 3-digit relyr plot requests
  * even 7-digit values overflow), and values beyond 2,147,483,647 exceed the
  * factor-variable level cap that margins over() relies on. whether a given run
  * crashes depends on the options requested, so this is a caution rather than an
  * error. the sglist domain matches the checks above: only values reaching the
  * treated estimation sample are ever injected into names
  local sgmaxlen 0
  foreach sgcase in `sglist' {
    if strlen("`sgcase'") > `sgmaxlen' local sgmaxlen = strlen("`sgcase'")
  }
  if `sgmaxlen' >= 8 | (`sgmaxlen' == 7 & "`makecfxplotsbysg'" != "") {
    wooldid_lead dis as text "{p 0 4 2}Caution: the subgroup variable takes values up to `sgmaxlen' digits long, which can make wooldid fail with an invalid-name error; recode it to smaller integers.{p_end}"
  }
  c_local sglist `sglist'
end

* ============================================================================
* A subgroup left with no treated post-treatment rows. wooldid_sgdom reads the subgroup list
* before the continuous-treatment dose drops (wooldid_dosecells), and those drops can take
* every treated post-treatment cell of one subgroup; its subgroup margins would then stop on
* Stata's unexplained factor-variable error. Called once, after the drops and before the
* regression, on runs with subgroups() and contreat(). Not called inside a replication, whose
* own drops (wooldid_dosepieces too) can do the same: there that margins error already makes
* the draw a failed replication, and refusing earlier would skip the sorts that run before
* those margins, leaving a different tie-breaking random state at the end of the run. The
* domain is the subgroup margins' own post-treatment subpopulation. assert, not count, so the
* caller's r() is left as it was; nothing is sorted or drawn
cap prog drop wooldid_sgleft
prog def wooldid_sgleft
version 16.0
  syntax , sg(name) sgl(string) tf(name) tv(name) ttrev(name) ifs(string asis)
  foreach sgcase of local sgl {
    cap assert `sg' != `sgcase' if `ifs' & `tf' == 1 & `tv' >= `ttrev'
    if _rc == 0 {
      dis as error "{p 0 4 2}Error: subgroup {bind:`sg' == `sgcase'} has no treated post-treatment cells left after the estimability checks.{p_end}"
      exit 459
    }
  }
end

* ============================================================================
* The histogramcohorteffects() diagnostic: per-cohort and per-cohort-period marginal effects,
* their histograms, and the matrix behind e(histogramestimates). Kept out of wooldid_worker
* for per-program compiled-size headroom. `___hist' is created by the caller and passed in by
* name: a tempname minted here would be dropped on return and the ereturn of
* e(histogramestimates) would fail. Plain program - it reads the fitted model from e() and
* must not post into it, and its margins calls consume their own r() immediately, so nothing
* outside depends on r() here.
cap prog drop wooldid_hist
prog def wooldid_hist
version 16.0
  syntax , h(name) iv(name) tv(name) tf(name) ttrevar(name) wtype(string) ifs(string asis) dfr(name) [att att_it att_i att_itime VERbose replace wa(string) wai(string) wait(string) ct(string) cet(string) pm(string asis) pmc(string asis) fcn(string) sp(string) elbl(string asis) celbl(string asis)]
  * re-establish the worker's own names, which the body below uses (`whichweight'
  * resolves w_att / w_att_i by double dereference, so both weight variables must exist
  * under their original names here)
  local ___hist `h'
  local _i `iv'
  local t `tv'
  local targetflag `tf'
  local ttre `ttrevar'
  local weight `wtype'
  local ifstatement `ifs'
  local defaultframe `dfr'
  local w_att `wa'
  local w_att_i `wai'
  local w_att_it `wait'
  local contreat `ct'
  local contreatelasticitytype `cet'
  local poismarginstext `pm'
  local poismarginstextC `pmc'
  local fcnoes `fcn'
  local saveplots `sp'
  local effecttype `elbl'
  local Ceffecttype `celbl'
  if "`verbose'" == "verbose" dis as text "{p 0 4 2}Wooldid is now producing histograms.{p_end}"
  * graph window management: graphs are created with name(..., replace) so re-runs overwrite wooldid's own prior graphs; the user's unrelated graphs are left in memory

  * we pool att with att_i b/c they conceptually should match into the same histograms
  if "`att_i'" == "att_i" |  "`att'" == "att"  {
    * WHY A DIFFERENT WEIGHT GIVES THE SAME PICTURE - this is exact, not approximate.
    * w_per_i and t_per_i are totals by(posttreatment, i), and every margins call here
    * carries subpop(... & `t' >= `ttre'), which pins posttreatment to 1 - so within each
    * over(i) group the divisors are constant, making w_att_i proportional to w_att and
    * w_att_itime proportional to w_att_it. margins' over() margin is a within-group
    * weighted mean and is invariant to a positive within-group rescaling of the weights.
    * The substitution exists only so a weight that may not have been generated is never
    * referenced (w_att needs att; w_att_itime needs att_itime). THE TRAP: widen the subpop
    * to include pre-periods and the divisors stop being constant within the group, and the
    * two weights stop agreeing - silently, since nothing here checks
    local whichweight w_att
    if "`att'" == "" local whichweight w_att_i
    qui margins [`weight'=``whichweight''], dydx(`targetflag') subpop(if `ifstatement' & `targetflag'==1 & `_i' != 0 & `t' >= `ttre') noestimcheck over(`_i') nose `poismarginstext' `fcnoes'
    * the SECOND HALF of r(b): targetflag enters as a factor variable, so margins returns
    * 2 x (number of over groups) columns - the 0.targetflag base first (always the omitted
    * level), the 1.targetflag effects second. The contreat call below reads ALL of r(b)
    * because contreat is continuous and there is no half to skip; "harmonizing" the two
    * would silently fill the histogram, and e(histogramestimates), with base-level margins.
    * The row names of the result are margins' column subnames and therefore carry wooldid's
    * own tempvars - volatile every run. That is deliberate scope (the help says the
    * histogram itself is the intended output); the cfx matrices get stable keys from
    * wooldid_cfxstripe and this matrix pointedly does not
    local matrixstartgrab floor(`=colsof(r(b))'/2)+1
    matrix `___hist' = r(b)[1, `matrixstartgrab'..`=colsof(r(b))']'
    matrix colnames `___hist' = att_i
    if "`contreat'" != "" {
      qui margins [`weight'=``whichweight''], `contreatelasticitytype'(`contreat') subpop(if `ifstatement' & `targetflag'==1 & `_i' != 0 & `t' >= `ttre') noestimcheck over(`_i') nose `poismarginstextC' `fcnoes'
      tempname ___Chist
      matrix `___Chist' = r(b)[1, 1..`=colsof(r(b))']'
      matrix `___hist' = (`___hist',`___Chist')
      matrix drop `___Chist'
      matrix colnames `___hist' = att_i ame_i
    }
    tempname wooldidframe
    frame create `wooldidframe'
    frame change `wooldidframe'
    qui svmat double `___hist'
    rename `___hist'1 att_i
    if "`contreat'" != "" rename `___hist'2 ame_i
    local bininserter
    if _N < 100 local bininserter bin(20)
    qui hist att_i, freq   xtitle("Cohort-Specific Average Treatment `effecttype'") name(hist_att_i, replace) gap(5) `bininserter' color(navy)
    if "`saveplots'" != "" qui graph save "`saveplots'_hist_att_i.gph", `replace'
    if "`contreat'" != "" qui hist ame_i, freq   xtitle("Cohort-Specific Average Marginal Treatment `Ceffecttype'") name(hist_ame_i, replace) gap(5) `bininserter' color(navy)
    if "`contreat'" != "" & "`saveplots'" != ""  qui graph save "`saveplots'_hist_ame_i.gph", `replace'
    frame change `defaultframe'
    frame drop `wooldidframe'
  }

  * bundle these for conceptually both generating the same histograms
  if "`att_itime'" == "att_itime" |  "`att_it'" == "att_it"  {
    * ONE ROW PER TREATED COHORT, under every estimand: this call is over(`_i') exactly as
    * the att/att_i call above is, so the att_it/att_itime column is the COHORT-LEVEL
    * average of that cohort's i-t cell effects taken under the cell weights - not a
    * distribution over cohort-by-period cells, and there is no per-cell object anywhere in
    * this program. The equal row count is load-bearing: it is the only reason the
    * horizontal concatenation below is conformable rather than r(503)
    qui margins [`weight'=`w_att_it'], dydx(`targetflag') subpop(if `ifstatement' & `targetflag'==1 & `_i' != 0 & `t' >= `ttre') noestimcheck over(`_i') nose `poismarginstext' `fcnoes'
    local matrixstartgrab floor(`=colsof(r(b))'/2)+1
    tempname ___hist2
    matrix `___hist2' = r(b)[1, `matrixstartgrab'..`=colsof(r(b))']'
    matrix colnames `___hist2' = att_itime
    if "`contreat'" != "" {
      tempname ___Chist2
      qui margins [`weight'=`w_att_it'], `contreatelasticitytype'(`contreat') subpop(if `ifstatement' & `targetflag'==1 & `_i' != 0 & `t' >= `ttre') noestimcheck over(`_i') nose `poismarginstextC' `fcnoes'
      matrix `___Chist2' = r(b)[1, 1..`=colsof(r(b))']'
      matrix `___hist2' = (`___hist2',`___Chist2')
      matrix drop `___Chist2'
      matrix colnames `___hist2' = att_itime ame_itime
    }
    tempname wooldidframe
    frame create `wooldidframe'
    frame change `wooldidframe'
    qui svmat double `___hist2'
    rename `___hist2'1 att_itime
    if "`contreat'" != "" rename `___hist2'2 ame_itime
    local bininserter
    if _N < 100 local bininserter bin(20)
    qui hist att_itime, freq   xtitle("Cohort-Specific i-t Cell Average Treatment `effecttype'") name(hist_att_itime, replace) gap(5) `bininserter' color(navy)
    if "`saveplots'" != "" qui graph save "`saveplots'_hist_att_itime.gph", `replace'
    if "`contreat'" != "" qui hist ame_itime, freq   xtitle("Cohort-Specific i-t Cell Average Marginal Treatment `Ceffecttype'") name(hist_ame_itime, replace) gap(5) `bininserter' color(navy)
    if "`contreat'" != "" &   "`saveplots'" != ""   qui graph save "`saveplots'_hist_ame_itime.gph", `replace'
    frame change `defaultframe'
    frame drop `wooldidframe'
    if "`att_i'" == "att_i" |  "`att'" == "att"  {
      matrix `___hist' = (`___hist',`___hist2')
    }
    else{
      matrix `___hist' = `___hist2'
    }
    cap matrix drop `___hist2'
  }
  if "`verbose'" == "verbose" dis as text "{p 0 4 2}Wooldid has finished producing histograms.{p_end}"

end

* ============================================================================
* The summarystats table: outcome and continuous-treatment distributions over the
* estimation sample, its pre and post halves, and the comparison rows. Split out of
* wooldid_worker to stay under the per-program compiled-size ceiling. The matrix name is
* minted by the CALLER and passed in: a tempname created here would be dropped on return
* and the ereturn of e(summarystats) would fail. The reference-period branch stays in the
* worker so the temp-name allocation order is untouched. Plain program, NOT rclass: the
* gstats calls consume their own r() line by line and the caller's r() is left standing.
* Only the thirteen locals the e() posts read come back.
cap prog drop wooldid_sumstat
prog def wooldid_sumstat
version 16.0
  syntax , ss(name) y(name) tvar(name) ttrevar(name) [ct(string) ctc(string) ctw(string) wi(string asis)]
  * re-establish the worker's own names, which the body below uses (the stat locals are
  * built by double dereference off `sumvar', so `y' and `contreat' must exist under
  * exactly those names here)
  local summarystats `ss'
  local t `tvar'
  local ttre `ttrevar'
  local contreat `ct'
  local contreatcontrols `ctc'
  local contreatwithin `ctw'
  local weightinserter `wi'
local rownamessum
if "`contreat'" == "" local sumvarlist y
if "`contreat'" != "" local sumvarlist y contreat
* gstats sum takes the user's weights exactly as typed: the regression weights pass through to these
* descriptive computations unchanged. two consequences
* worth knowing before quoting this table. official summarize does not accept pweights at all (r(101)
* "pweights not allowed"), so e(summarystats) cannot be reproduced with summarize under pweights. and
* gstats' pweighted sd divides the weighted sum of squares by (sum of weights - 1), the divisor official
* summarize uses under fweights and iweights, so it moves with the SCALE of the weights (weights that sum
* to 1 give an sd in the millions), where the aweighted sd, the means and the percentiles do not. the table is
* deliberately not routed through [aweight]: it follows the summarizing command's own behaviour.
foreach sumvar in `sumvarlist' {
  local sumvar2 c
  if "`sumvar'" == "y" local sumvar2 y
  qui gstats sum ``sumvar'' `weightinserter' if e(sample), detail
  local `sumvar'_mean = r(mean)
  local `sumvar'_med = r(p50)
  local `sumvar'_sd = r(sd)
  local `sumvar'_p25 = r(p25)
  local `sumvar'_p75 = r(p75)
  local `sumvar'_iqr = ``sumvar'_p75' - ``sumvar'_p25'
  local `sumvar'_min = r(min)
  local `sumvar'_max = r(max)
  local rownamessum `rownamessum' `sumvar2'_insample

  * do the same in the pre-treatment treated sample
  if "`sumvar'" == "y" | ("`contreatcontrols'" != "untreatedZero" & "`sumvar'" == "contreat") {
    qui gstats sum ``sumvar'' `weightinserter' if e(sample) & `ttre' <. & `t' < `ttre', detail
    local `sumvar'pre_mean = r(mean)
    local `sumvar'pre_med = r(p50)
    local `sumvar'pre_sd = r(sd)
    local `sumvar'pre_p25 = r(p25)
    local `sumvar'pre_p75 = r(p75)
    local `sumvar'pre_iqr = ``sumvar'pre_p75' - ``sumvar'pre_p25'
    local `sumvar'pre_min = r(min)
    local `sumvar'pre_max = r(max)
    local rownamessum `rownamessum' `sumvar2'_pretreat
  }

  * do the same in the post-treatment treated sample
  qui gstats sum ``sumvar'' `weightinserter' if e(sample) & `ttre' <. & `t' >= `ttre', detail
  local `sumvar'post_mean = r(mean)
  local `sumvar'post_med = r(p50)
  local `sumvar'post_sd = r(sd)
  local `sumvar'post_p25 = r(p25)
  local `sumvar'post_p75 = r(p75)
  local `sumvar'post_iqr = ``sumvar'post_p75' - ``sumvar'post_p25'
  local `sumvar'post_min = r(min)
  local `sumvar'post_max = r(max)
  local rownamessum `rownamessum' `sumvar2'_posttreat

  * do the same in the control group (units never treated in-window: `ttre' == . covers never-treated and out-of-window-treated units)
  if "`contreatwithin'" == "" & ("`sumvar'" == "y" | ("`contreatcontrols'" != "untreatedZero" & "`sumvar'" == "contreat"))  {
    qui gstats sum ``sumvar'' `weightinserter' if e(sample) & `ttre' == ., detail
    local `sumvar'con_mean = r(mean)
    local `sumvar'con_med = r(p50)
    local `sumvar'con_sd = r(sd)
    local `sumvar'con_p25 = r(p25)
    local `sumvar'con_p75 = r(p75)
    local `sumvar'con_iqr = ``sumvar'con_p75' - ``sumvar'con_p25'
    local `sumvar'con_min = r(min)
    local `sumvar'con_max = r(max)
    local rownamessum `rownamessum' `sumvar2'_control

  }
}

* store these into a summary stats matrix
matrix `summarystats' = (`y_mean' , `y_med', `y_sd', `y_iqr', `y_p25', `y_p75', `y_min', `y_max')
matrix `summarystats' = `summarystats' \ (`ypre_mean' , `ypre_med', `ypre_sd', `ypre_iqr', `ypre_p25', `ypre_p75', `ypre_min', `ypre_max')
matrix `summarystats' = `summarystats' \ (`ypost_mean' , `ypost_med', `ypost_sd', `ypost_iqr', `ypost_p25', `ypost_p75', `ypost_min', `ypost_max')
if "`contreatwithin'" == "" matrix `summarystats' = `summarystats' \ (`ycon_mean' , `ycon_med', `ycon_sd', `ycon_iqr', `ycon_p25', `ycon_p75', `ycon_min', `ycon_max')

if "`contreat'" != "" {
  matrix `summarystats' = `summarystats' \ (`contreat_mean' , `contreat_med', `contreat_sd', `contreat_iqr', `contreat_p25', `contreat_p75', `contreat_min', `contreat_max')
  if "`contreatcontrols'" != "untreatedZero"  matrix `summarystats' = `summarystats' \ (`contreatpre_mean' , `contreatpre_med', `contreatpre_sd', `contreatpre_iqr', `contreatpre_p25', `contreatpre_p75', `contreatpre_min', `contreatpre_max')
  matrix `summarystats' = `summarystats' \ (`contreatpost_mean' , `contreatpost_med', `contreatpost_sd', `contreatpost_iqr', `contreatpost_p25', `contreatpost_p75', `contreatpost_min', `contreatpost_max')
  if "`contreatwithin'" == "" & "`contreatcontrols'" != "untreatedZero"  matrix `summarystats' = `summarystats' \ (`contreatcon_mean' , `contreatcon_med', `contreatcon_sd', `contreatcon_iqr', `contreatcon_p25', `contreatcon_p75', `contreatcon_min', `contreatcon_max')
}

matrix colnames `summarystats' = mean median sd iqr p25 p75 min max
matrix rownames `summarystats' = `rownamessum'
  c_local ypre_mean `ypre_mean'
  c_local ypre_med `ypre_med'
  c_local ypre_sd `ypre_sd'
  c_local ypre_iqr `ypre_iqr'
  c_local contreat_mean `contreat_mean'
  c_local contreat_med `contreat_med'
  c_local contreat_sd `contreat_sd'
  c_local contreatpre_mean `contreatpre_mean'
  c_local contreatpre_med `contreatpre_med'
  c_local contreatpre_sd `contreatpre_sd'
  c_local contreatpost_mean `contreatpost_mean'
  c_local contreatpost_med `contreatpost_med'
  c_local contreatpost_sd `contreatpost_sd'
end

* label a subgroup-by-horizon margins call from its OWN colnames, with a positional
* omission scan: every column carrying margins' o. marker is dropped from the six-row table
* (and from b/V when given), a caution names the dropped horizons, and the relative periods
* of the kept columns come back as the column matrix rel(), the rowname membership list
* lbl() and the strict per-column label list f2l(). serves the binary call (first() = the
* 1.targetflag half, strip(1.targetflag)) and the continuous-treatment call
* (kind(continuous-treatment)). lives outside wooldid_worker to conserve that program's
* compiled-size headroom. the caller consumes r() first: the single-level fallback below is
* rclass and wipes it
cap prog drop wooldid_sglbl
prog def wooldid_sglbl
  syntax , names(string) tab(name) mint(real) sg(string) tvar(name) fb(string asis) rel(name) lbl(name) [f2l(name) b(name) v(name) first(integer 1) strip(string) kind(string)]
  local kk = cond("`kind'" == "", "", "`kind' ")
  local keep
  local droplbl
  local ndrop 0
  local idx 0
  foreach nm of local names {
    local ++idx
    if strpos("`nm'", "o.") != 0 {
      local ++ndrop
      if regexm("`nm'", "^([0-9]+)") {
        local drel = real(regexs(1)) - `mint' - 1
        if `drel' < 0 local droplbl `droplbl' pre`=abs(`drel')'
        else          local droplbl `droplbl' post`drel'
      }
    }
    else local keep `keep' `idx'
  }
  c_local wdsg_skip 0
  c_local `lbl'
  if "`f2l'" != "" c_local `f2l'
  if `ndrop' > 0 {
    wooldid_lead dis as text "{p 0 4 2}Caution: the `kk'relative period effect(s) `droplbl' are not estimable for subgroup `sg' and are dropped from its `kk'event study.{p_end}"
    if "`keep'" == "" {
      wooldid_lead dis as text "{p 0 4 2}Caution: no `kk'relative period effect is estimable for subgroup `sg', so its `kk'event study was skipped.{p_end}"
      c_local wdsg_skip 1
      exit
    }
  }
  * relative periods from the kept names. margins names a single-level over() result
  * without the level (it returns 1.targetflag, or nothing, as the relevant level, because
  * the subpop made over(_t) irrelevant), so fall back to the realized levels of the
  * subpop when a kept name does not parse - a levelsof pass costs more than the text
  * processing on large data, hence not by default
  local kn
  foreach k of local keep {
    local w : word `k' of `names'
    local kn `kn' `w'
  }
  local kn = subinstr("`kn'", "bn", "", .)
  local kn = subinstr("`kn'", "`tvar'", "", .)
  if "`strip'" != "" local kn = subinstr("`kn'", "`strip'", "", .)
  local ok 1
  foreach w of local kn {
    if !regexm("`w'", "^[0-9]+[.]?$") local ok 0
  }
  * TWO THINGS THIS FALLBACK COSTS. (a) Alignment: the recovered levels are paired with
  * `keep' BY POSITION in the loop below, so correctness needs glevelsof's ascending order
  * and a subpop that realizes exactly this margins call's estimable levels. The wordcount
  * check below errors 459 on a size mismatch and cannot see a same-size set mismatch -
  * that case mislabels every horizon silently. (b) r() clobber: this program is NOT rclass,
  * so glevelsof's r() overwrites the CALLER's r() whenever this branch fires. Callers must
  * consume r() before calling wooldid_sglbl
  if `ok' == 0 | wordcount("`kn'") == 0 qui glevelsof(`tvar') if `fb', clean local(kn)
  if wordcount("`kn'") != wordcount("`keep'") {
    dis as error "{p 0 4 2}Error: something about your given data/specification has uncovered a novel wooldid bug; please report it with information about your situation and the following text: the `kk'event-study margins for subgroup `sg' returned `=wordcount("`keep'")' estimable columns but `=wordcount("`kn'")' relative-period labels could be recovered for them.{p_end}"
    exit 459
  }
  local relcol
  local lbls
  local f2lbls
  foreach w of local kn {
    * the package-wide internal-time identity, inverted: _t = relyr + min_t + 1, so
    * relyr = level - min_t - 1. `mint' must be the SAME min_t the margins call was built
    * on, and `w' is the factor-variable token margins put in the colname. An off-by-one
    * here does not error - it relabels every horizon of this subgroup's event study (pre1
    * printed as post0), and those labels then drive rowname membership and the f2l column
    * labels. The drop caution's labels use the identical line, so the two must stay in step.
    * lbl() is a MEMBERSHIP list consumed by a strpos() test.
    * Never index lbl() positionally and never take a column count from it - f2l() is the
    * strict one-token-per-kept-column list. (The worker records what positional use costs:
    * a namelist shorter than the matrix makes Stata pad by repeating the LAST name, r(0)
    * and no warning, shifting every later row onto the next quantity's label)
    local r = `w' - `mint' - 1
    if `r' >= 0 local lbls `lbls' post`r'
    if `r' < 0 local lbls `lbls' pre`=abs(`r')'
    local f2lbls `f2lbls' `=cond(`r' < 0, "pre" + strofreal(abs(`r')), "post" + strofreal(`r'))'
    if "`relcol'" == "" local relcol `r'
    else local relcol `relcol' , `r'
  }
  matrix `rel' = (`relcol')'
  * the six-row table keeps the estimable columns only (column by column, as the in-line
  * code did, so an undropped call is the same slice as before)
  tempname kt
  local firstk 1
  foreach k of local keep {
    local c = `first' + `k' - 1
    if `firstk' {
      matrix `kt' = `tab'[1..6, `c']
      local firstk 0
    }
    else matrix `kt' = (`kt', `tab'[1..6, `c'])
  }
  matrix `tab' = `kt'
  if "`b'" != "" & `ndrop' > 0 {
    local keepm = subinstr(trim("`keep'"), " ", ",", .)
    mata: st_matrix("`b'", st_matrix("`b'")[1, (`keepm')])
    * fast mode hands b alone (no covariance is captured or posted there), so v() is optional
    if "`v'" != "" mata: st_matrix("`v'", st_matrix("`v'")[(`keepm'), (`keepm')])
  }
  c_local `lbl' `lbls'
  if "`f2l'" != "" c_local `f2l' `f2lbls'
end

* woolcontrols()'s cell slopes are silently inert when no cohort-period cell holds within-cell
* variation in a control: its x' is 0 on every row, so it adds no cell slope terms. twin of the
* contreat screen in the worker: a named caution, since nothing else says which control.
* zero() names the controls found without within-cell variation when the terms were built.
* Under noabsorb, slp() holds each control's slope copy z, in the order of cn(), and the i-by-x
* slopes are the e(b) terms i.ui#c.z. Two kinds of omitted i-by-x slope leave the effects as
* they are: one, because the i slopes and the t slopes both sum to x, and those of the levels of
* i within which the control does not vary on e(sample) (rows of positive weight), or within
* whose every level of an fe() variable nested in i it does not vary, which the fixed effects
* span. Of the other levels all but one can be estimated; k is that number less the slopes
* the engine estimated (terms spelled #c.z; an omitted one is spelled #co.z, whatever base mark
* its level carries). A positive k counts levels whose slope the data could not fit (a treated
* i whose untreated rows hold one value of x), which take the slope of the level the engine
* left as the base.
* The period slopes, the e(b) terms i.ut#c.z, are counted the same way, as p: the periods within
* which z varies on e(sample) less the slopes estimated, less one when no level of i is counted
* above (z is then spanned by the i and fe() effects, so the slope the two sums share falls on
* a period slope; otherwise it falls on an i slope and is in k). A positive p counts periods
* whose slope the untreated rows could not fit (a period in which they hold one value of x).
* When that count is positive it is checked against a regression of the period slopes alone,
* this control's and those of the controls before it, on the same rows with the i, t and fe()
* effects absorbed and no cell term: p is the slopes estimated there less those estimated in
* the model, which leaves out every slope the fixed effects span (x = t less a unit's birth
* year under fe(unit), say). Having fewer columns, that regression estimates at least as many;
* when it fails or estimates fewer, the first count stands. Its outcome is sin(_n): with an
* outcome the fixed effects span, reghdfe marks every slope omitted, and _n itself is one on a
* panel sorted by unit and period. The model's e() are held around that regression, and the
* random state that breaks ties in a sort, which reghdfe advances, is put back after it
cap prog drop wooldid_icscreen
prog def wooldid_icscreen
  syntax , [zero(string) slp(string) cn(string) ui(name) ut(name) es(name) wt(string) fe(string)]
  foreach nm of local zero {
    wooldid_lead dis as text "{p 0 4 2}Caution: the woolcontrols() control `nm' does not vary within any treated cohort-period cell, so it adds no cell slope terms.{p_end}"
  }
  if "`slp'" == "" exit
  tempvar s lo hi v fv tg dv
  tempname wch
  qui gen byte `s' = `es' & (`wt') > 0
  local j 0
  local wczl
  foreach z of local slp {
    local ++j
    local wczl `wczl' `z'
    qui gegen double `lo' = min(`z') if `s', by(`ui')
    qui gegen double `hi' = max(`z') if `s', by(`ui')
    qui gen byte `v' = `lo' < `hi' if `s'
    qui drop `lo' `hi'
    foreach f of local fe {
      local f = regexr("`f'", "^i\.", "")
      cap confirm variable `f', exact
      if _rc continue
      qui gegen double `lo' = min(`ui') if `s', by(`f')
      qui gegen double `hi' = max(`ui') if `s', by(`f')
      qui count if `s' & `lo' != `hi'
      local wcn = r(N)
      qui drop `lo' `hi'
      if `wcn' > 0 continue
      qui gegen double `lo' = min(`z') if `s', by(`f')
      qui gegen double `hi' = max(`z') if `s', by(`f')
      qui gegen byte `fv' = max(`lo' < `hi') if `s', by(`ui')
      qui replace `v' = 0 if `fv' == 0
      qui drop `lo' `hi' `fv'
    }
    qui gegen byte `tg' = tag(`ui') if `s' & `v' == 1
    qui count if `tg' == 1
    local wcv = r(N)
    qui drop `v' `tg'
    mata: st_local("wce", strofreal(sum(regexm(st_matrixcolstripe("e(b)")[., 2], "^[0-9]+[bn]*\.`ui'#c\.`z'$"))))
    local k = `wcv' - 1 - `wce'
    qui gegen double `lo' = min(`z') if `s', by(`ut')
    qui gegen double `hi' = max(`z') if `s', by(`ut')
    qui gegen byte `tg' = tag(`ut') if `s' & `lo' < `hi'
    qui count if `tg' == 1
    local wctv = r(N)
    qui drop `lo' `hi' `tg'
    mata: st_local("wcte", strofreal(sum(regexm(st_matrixcolstripe("e(b)")[., 2], "^[0-9]+[bn]*\.`ut'#c\.`z'$"))))
    local p = `wctv' - `wcte' - (`wcv' == 0)
    if `p' > 0 {
      cap drop `dv'
      qui gen double `dv' = sin(_n)
      local wcsrs = c(sortrngstate)
      _estimates hold `wch', restore
      cap qui reghdfe `dv' i.`ut'#c.(`wczl') if `s', absorb(i.`ui' i.`ut' `fe') keepsingletons tol(1e-12)
      if _rc == 0 {
        mata: st_local("wcte2", strofreal(sum(regexm(st_matrixcolstripe("e(b)")[., 2], "^[0-9]+[bn]*\.`ut'#c\.`z'$"))))
        if `wcte2' >= `wcte' local p = `wcte2' - `wcte'
      }
      _estimates unhold `wch'
      set sortrngstate `wcsrs'
    }
    local nm : word `j' of `cn'
    if `k' > 0 & `p' > 0 wooldid_lead dis as text "{p 0 4 2}Caution: woolcontrols() could not estimate the cohort slope on `nm' for `k' cohort(s) or the period slope for `p' period(s); effects for those cohorts and periods depend on which slopes Stata omitted.{p_end}"
    else if `k' > 0 wooldid_lead dis as text "{p 0 4 2}Caution: woolcontrols() could not estimate the cohort slope on `nm' for `k' cohort(s); effects for those cohorts depend on which slopes Stata omitted.{p_end}"
    else if `p' > 0 wooldid_lead dis as text "{p 0 4 2}Caution: woolcontrols() could not estimate the period slope on `nm' for `p' period(s); effects for those periods depend on which slopes Stata omitted.{p_end}"
  }
end


* screens for cluster-robust variance pathologies around the continuous-treatment (ame)
* machinery. lives outside wooldid_worker for per-program size headroom. four modes, in the
* order the program implements them - detect and vzero are described below; the other two
* are:
*   bycoh: the per-treated-cohort point-identification screen for
*     contreatcontrols(byCohort). returns r(fail); the caller raises error 459. it runs
*     regardless of the fastnose/impvalues gate below, because point
*     identification rather than variance is at stake.
*   sescan: the belt-and-braces duplicate-standard-error signature. returns r(ndup);
*     caution only. this is the mode the worker's ame-family call asks for.
*   detect: the structural predicate - with a cluster-type VCE and contreat() active, if any
*     treated cohort-by-period cell of the realized estimation sample has two or more rows,
*     all in a single cluster, the plug-in CRVE cannot see within-cell dose variation: the ame
*     "standard errors" it would deliver collapse toward the variance of the absorbed
*     baseline dose control (in the basic/byTime cases they are that variance, identically
*     across every ame quantity), so they do not measure the sampling variability of the ame
*     estimates. any-cell semantics is load-bearing: partial containment (a cluster variable
*     nesting only some cells) still contaminates the V while presenting a full-rank matrix.
*     rank/eigenvalue guards are deliberately not used (the byTime case posts a full-rank V
*     that is still 100 percent blind to within-cell noise). a one-row cell is not counted:
*     it has no within-cell variation, its own intercept fits it exactly, and its zero score
*     leaves the V untouched. returns r(fire) and r(ncells), the contained cells of two or more
*     rows under the first cluster variable that contains any. the worker refuses or cautions
*     on it.
*   vzero: detects an estimation VCE that carries no identified variance - an exactly zero
*     matrix (Stata's `ereturn post` screen zeroes a nonsymmetric/highly-singular VCE
*     wholesale, destroying valid entries in transit, and the quiet estimation call swallows
*     the only warning) or rounding residue below the relative floor in the mode's body.
*     returns r(vzero) and prints nothing; the worker prints the caution.
* the predicate is never evaluated on the fastnose path (no variances exist there), under
* impvalues (IM inference is cross-cluster dispersion - the estimator class that remains
* valid under cell saturation).
cap prog drop wooldid_amescreen
prog def wooldid_amescreen, rclass
version 16.0
  syntax , mode(string) [icell(string) tcell(string) tflag(string) esamp(string) clusvars(string) contreat(string) semat(string) iorig(string) tvar(string) timevar(string) types(string) ccrtol(string)]
  if "`mode'" == "detect" {
    local fire 0
    local ncells 0
    tempvar amecl ametag amerows
    * rows per treated cell on the same domain; a one-row cell is never counted as contained
    qui gegen double `amerows' = count(`tflag') if `esamp' & `tflag' == 1, by(`icell' `tcell')
    * the first cluster variable that contains a cell decides the screen, and its count of
    * contained cells is the one reported; the remaining variables are not read
    foreach cv of local clusvars {
      cap drop `amecl'
      qui gegen double `amecl' = nunique(`cv') if `esamp' & `tflag' == 1, by(`icell' `tcell')
      cap drop `ametag'
      qui gegen byte `ametag' = tag(`icell' `tcell') if `esamp' & `tflag' == 1 & `amecl' == 1 & `amerows' >= 2
      qui count if `ametag' == 1
      if r(N) > 0 {
        local fire 1
        local ncells = r(N)
        continue, break
      }
    }
    return scalar fire = `fire'
    return scalar ncells = `ncells'
    exit
  }
  if "`mode'" == "ccref" {
    * the reference-pool dose-variation screen: a hard r(459) for all four contreatcontrols
    * types, at a relative tolerance of about 1e-5. Every type inserts a BASELINE DOSE SLOPE and
    * differs only in what it lets that slope vary over: basic over nothing, byTreated over
    * ever-treated status, byTtre over the onset value, byTime over the calendar period,
    * byCohort over the cohort. Whatever the grouping, the slope for a group is identified ONLY
    * by dose variation among that group's reference rows - the cells coded `tcell' == 0, since
    * every other cell carries its own dose term. No variation there and the slope is
    * unestimable, the solver picks arbitrarily, and the run reports a number that is wrong
    * rather than missing.
    *
    * WHY A REFUSAL AND NOT A CAUTION. Where it fires it fires on 100% of draws - the fire is a
    * deterministic function of panel geometry, not a tail event - and the count of dangerous
    * groups equals wooldid's own count of dropped treatment-interaction coefficients. byCohort's
    * screen is an unconditional r(459) with no safety() gate, and this follows it.
    *
    * WHY IT FIRES UNDER contreatwithin. contreatwithin does not rescue the misspecification: on
    * a design with no never-treated units and dose zero before onset, basic + contreatwithin can
    * report a sign-flipped ame with se 1.6e-15, p 0.000 and not one caution.
    *
    * WHY EVERY REQUESTED TYPE IS SCREENED, not just the most intensive one. The types compose:
    * contreatcontrols(basic byTime) returns byTime's wrong number while plain basic on the same
    * data is exact, so a screen that looked at only "the" type would pass it through.
    *
    * THE TOLERANCE IS RELATIVE AND NOT ZERO. An exactly-collinear reference pool is not the only
    * failing one: the reported estimate stays pinned to the collinear wrong answer out to a
    * relative sd of about 1e-5 and only becomes correct above it, so `sd == 0` alone would pass
    * through a band of runs that are just as wrong.
    local fail 0
    local ccrtype
    local ccrgrp
    local ccrn 0
    tempname ccrsd
    tempvar ccrby ccrsdg ccrng ccrtag
    foreach ccrt in basic byTreated byTtre byTime {
      if strpos("`types'", "`ccrt'") == 0 continue
      * the sample sd that anchors the tolerance is taken once, at the first type that is
      * screened, so a run with none of them (byCohort alone) pays nothing for it
      if "`ccrsdset'" == "" {
        qui gstats sum `contreat' if `esamp'
        scalar `ccrsd' = r(sd)
        if `ccrsd' >= . | `ccrsd' <= 0 {
          return scalar fail = 0
          exit
        }
        local ccrsdset 1
      }
      cap drop `ccrby'
      if "`ccrt'" == "basic"      qui gen double `ccrby' = 1
      if "`ccrt'" == "byTreated"  qui gen double `ccrby' = (`tvar' == .)
      if "`ccrt'" == "byTtre"     qui gen double `ccrby' = `tvar'
      if "`ccrt'" == "byTime"     qui gen double `ccrby' = `timevar'
      * gegen's by() puts missing in a group of its own, which is what byTtre wants: the
      * never-treated ARE one onset group and share one slope
      cap drop `ccrsdg'
      cap drop `ccrng'
      qui gegen double `ccrsdg' = sd(`contreat')    if `esamp' & `tcell' == 0, by(`ccrby')
      qui gegen double `ccrng'  = count(`contreat') if `esamp' & `tcell' == 0, by(`ccrby')
      qui count if `esamp' & `tcell' == 0 & (`ccrng' < 2 | `ccrsdg' >= . | `ccrsdg' <= `ccrtol'*`ccrsd')
      if r(N) == 0 continue
      cap drop `ccrtag'
      qui gegen byte `ccrtag' = tag(`ccrby') if `esamp' & `tcell' == 0 & (`ccrng' < 2 | `ccrsdg' >= . | `ccrsdg' <= `ccrtol'*`ccrsd')
      qui count if `ccrtag' == 1
      local ccrn = r(N)
      qui gstats sum `ccrby' if `ccrtag' == 1, meanonly
      local ccrgrp = r(min)
      local ccrlist
      if "`ccrt'" == "byTime" {
        qui glevelsof `ccrby' if `ccrtag' == 1, clean local(ccrlist)
      }
      local ccrtype `ccrt'
      local fail 1
      continue, break
    }
    if `fail' {
      if "`ccrtype'" == "basic" dis as error "{p 0 4 2}Error: the continuous treatment variable `contreat' has no usable variation in the reference period or in the control group, scuppering identification of treatment effects.{p_end}"
      if "`ccrtype'" == "byTreated" dis as error "{p 0 4 2}Error: the continuous treatment variable `contreat' has no usable variation in the reference period for either the treatment group or the control group. The specification is thus unidentified.{p_end}"
      if "`ccrtype'" == "byTtre" dis as error "{p 0 4 2}Error: the continuous treatment variable `contreat' has no usable variation in the reference period for at least one treatment onset group (or for the control group). The specification is thus unidentified.{p_end}"
      if "`ccrtype'" == "byTime" {
        dis as error "{p 0 4 2}Error: the continuous treatment variable `contreat' has no usable variation in the control group for at least one period, or possibly in the reference period. This specification is not identified.{p_end}"
      }
    }
    return scalar fail = `fail'
    return scalar n = `ccrn'
    return local type `ccrtype'
    exit
  }
  if "`mode'" == "bycoh" {
    * per-treated-cohort point-identification screen for contreatcontrols(byCohort). The
    * cohort-specific baseline dose slope is identified only by dose variation across the
    * cohort's untreated/reference-pool observations (the omitted base cell, tcell == 0; every
    * other cell carries its own dose term). Zero variation there -> the slope is unestimable
    * and that cohort's AME decomposition is solver-arbitrary -> hard refusal (caller raises
    * r459, in the style of the pre-treatment-period sufficiency errors). Runs regardless of
    * VCE/fastnose/impvalues: point identification is at stake, not variances.
    * Note the cell coding: `_i' pools all tcell==0 rows (reference + never-treated) into cohort
    * code 0, so treated cohorts must be grouped by the original cohort variable among treated
    * rows (tvar = the working onset variable; treated rows carry a nonmissing onset)
    tempvar bctr bcref bchas bcsd bcn
    qui gen byte `bctr' = (`tvar' < .) & `esamp'
    qui gen byte `bcref' = (`tcell' == 0) if `bctr'
    qui gegen byte `bchas' = max(`bcref') if `bctr', by(`iorig')
    qui gegen double `bcsd' = sd(`contreat') if `bctr' & `tcell' == 0, by(`iorig')
    qui gegen double `bcn' = count(`contreat') if `bctr' & `tcell' == 0, by(`iorig')
    local fail 0
    tempname bcmin bcsamp
    scalar `bcmin' = .
    * a relative tolerance, not an exact-zero test: the reported estimate stays pinned to
    * the collinear wrong answer out to a relative sd of about 1e-5 and only becomes correct
    * above it, so an exact-zero test would pass a whole band of runs that are just as wrong.
    * it is the same relative tolerance the ccref screen uses, so the two move together by
    * construction
    qui gstats sum `contreat' if `esamp'
    scalar `bcsamp' = r(sd)
    if `bcsamp' >= . | `bcsamp' <= 0 scalar `bcsamp' = 0
    qui count if `bctr' & `bchas' == 0
    if r(N) > 0 {
      qui gstats sum `iorig' if `bctr' & `bchas' == 0, meanonly
      scalar `bcmin' = r(min)
    }
    qui count if `bctr' & `bcref' == 1 & (`bcn' < 2 | `bcsd' <= 1e-5*`bcsamp' | `bcsd' >= .)
    if r(N) > 0 {
      qui gstats sum `iorig' if `bctr' & `bcref' == 1 & (`bcn' < 2 | `bcsd' <= 1e-5*`bcsamp' | `bcsd' >= .), meanonly
      if r(min) < `bcmin' scalar `bcmin' = r(min)
    }
    if `bcmin' < . {
      local fail 1
      dis as error "{p 0 4 2}Error: the continuous treatment variable `contreat' has no variation in the reference period for at least one treated cohort, or possibly in the control group. This specification is unidentified.{p_end}"
    }
    return scalar fail = `fail'
    exit
  }
  if "`mode'" == "sescan" {
    * generalizable belt-and-braces guard: >=3 reported standard errors that are
    * pairwise identical to ~14 digits under a cluster-type VCE is the signature of a
    * degenerate variance being mis-attributed across quantities (legitimately
    * identical SEs arise on balanced UNCLUSTERED designs, hence the caller's gate).
    * Caution only - the structural predicate is the enforcement layer.
    tempname sesc
    matrix `sesc' = `semat'
    local sn = rowsof(`sesc')
    local sdup 0
    if `sn' >= 3 {
      forval sa = 1/`=`sn'-1' {
        local sva = `sesc'[`sa', 2]
        local sba = `sesc'[`sa', 1]
        if `sva' >= . | `sva' == 0 continue
        local smatch 1
        forval sb = `=`sa'+1'/`sn' {
          local svb = `sesc'[`sb', 2]
          local sbb = `sesc'[`sb', 1]
          * identical SE with a DIFFERING point estimate is the mis-attribution
          * signature; identical (b, se) pairs are legitimately coincident estimands
          if `svb' < . & `svb' != 0 & reldif(`sva', `svb') <= 1e-12 & reldif(`sba', `sbb') > 1e-9 local ++smatch
        }
        if `smatch' > `sdup' local sdup = `smatch'
      }
    }
    if `sdup' >= 3 {
      wooldid_lead dis as text "{p 0 4 2}Caution: `sdup' standard errors appear to be identical under a cluster-type VCE. This usually indicates a failure of analytic clustered standard error estimation.{p_end}"
    }
    return scalar ndup = `sdup'
    exit
  }
  if "`mode'" == "vzero" {
    local vzero 0
    tempname vchk
    cap matrix `vchk' = e(V)
    if _rc == 0 {
      * a floor, not an exact-zero test. a cluster-robust sandwich that is rank deficient in
      * every direction returns cancellation residue rather than zeros, so a screen keyed on
      * exact zero stays silent while every standard error in the run is of order 1e-15. the
      * floor is relative to the fit's own largest coefficient, which makes it equivariant in
      * the units of y - invariant to 8 significant figures across 18 orders of y-scale. an
      * absolute floor is not, which is why the anchor is there.
      *
      * the band: write r = sqrt(max|e(V)|) / max|e(b)|, and the screen fires iff r <= 1e-12.
      * across the regression battery's 135 stage-1 fits r runs from 2.3e-04 to 5.6e-01, median
      * 7.0e-02, so the nearest healthy run sits 8.4 orders above the band. the smallest r a
      * fit that still carries a residual can reach is 2.6e-09, and that is a model
      * reproducing its own outcome to nine digits; the residue case sits 2.4 orders below the
      * band. rescaling a regressor moves b and se together, so the anchor fails safe.
      *
      * known limit: the residue is accumulated rounding, so on this degeneracy it grows
      * linearly in the row count - r is about 8.0e-18 * N - and crosses the band near 1.2e5
      * rows, above which such a design escapes the screen. no constant band repairs that: the
      * exact-fit floor falls as about 2.0e-7/sqrt(N) while residue rises linearly, and the two
      * classes meet near 8.5e6 rows. an N-aware floor is the shape of that remedy, not built.
      *
      * the anchor is inline rather than a named Mata function on purpose: a `clear mata' typed
      * before the call removes a named helper from a build loaded with `do <path>' (test_preflight
      * does this), and the call would die with r(3499). editmissing covers a missing
      * coefficient and the trailing \ 0 covers an absent or all-missing e(b), which collapses
      * the predicate to max|e(V)| <= 0, the exact-zero test, so an exactly zero e(V)
      * always trips the screen.
      mata: st_local("vzero", strofreal(max(abs(st_matrix(st_local("vchk")))) <= (1e-12*max(editmissing(abs(vec(st_matrix("e(b)"))),0) \ 0))^2))
    }
    * detection only: the worker prints the caution from r(vzero)
    return scalar vzero = `vzero'
    exit
  }
  dis as error "{p 0 4 2}Error: something about your given data/specification has uncovered a novel wooldid bug; please report it with information about your situation and the following text: wooldid_amescreen: unknown mode `mode'{p_end}"
  exit 198
end


* the dose levels of a continuous-treatment plot that are structural zeros, drawn as the
* event-study figures draw one: a point at 0 on the line, with no band. Called by wooldid_cfxplots
* on a dose matrix's plot rows (data row r is matrix row r, before the sort), for a figure drawn
* from the matrix with levels left out (wooldid_cfxfig's 2). A row with no estimate whose level
* has an estimate in the plot's ATT matrix (cfxatt_ with the same suffix, same lattice_<k> row)
* is one: the ATT level was estimated, so the dose margin was computed and left out by
* wooldid_cfxone because no dose-slope term at that level survived. Only the plot data change:
* e(cfxame_*) keeps the level missing, and the 0 does not count toward wooldid_cfxfig's two
* estimated levels. A level whose ATT has no estimate either stays a gap
cap prog drop wooldid_cfxsz
prog def wooldid_cfxsz
version 16.0
  args m nm
  wooldid_cfxfig `m' ame
  if `wdcfxfig' != 2 exit
  local an = "cfxatt" + substr("`nm'", 7, .)
  cap confirm matrix e(`an')
  if _rc != 0 exit
  tempname A
  matrix `A' = e(`an')
  local arn : rownames `A'
  local mrn : rownames `m'
  forval r = 1/`=rowsof(`m')' {
    if `m'[`r', 1] < . continue
    local k : list posof "`: word `r' of `mrn''" in arn
    if `k' == 0 continue
    * the structural-zero branch: without this line the level stays a gap
    if `A'[`k', 1] < . qui replace b = 0 in `r'
  }
end

* event-study plots, kept out of wooldid_worker for per-program size headroom. reads e() plus
* the two per-call options only; runs inside its own tempname frame and returns to the
* caller's frame on the normal path. on an error inside this program, stata auto-drops the
* tempname frame and the wooldid shell's rc-gated epilogue restores the caller's frame.
cap prog drop wooldid_cfxplots
prog def wooldid_cfxplots
version 16.0
  * continuous-treatment (cfx) plots drawn from the posted e(cfx*) matrices - under bootstrap()
  * those are the rewired ones, so the bands are the displayed family's. A twoway rendering
  * (connected estimate, rarea band) of what marginsplot draws from the margins results in an
  * analytic run: same names, same titles, same saveplots() files, plus one <saveplots>_cfx.dta
  * holding every plotted point. Rows without both bounds (cfxplotnose, fast mode, or a
  * cell the replications left without an interval) have no interval of their own: with no
  * bounds on any row the figure is the line alone. Which matrices get a figure is
  * wooldid_cfxfig's rule: none for a one-row matrix (a plot that realizes a single lattice
  * level) or a dose matrix with fewer than two estimates; their rows still go to the plot-data
  * file, with missing values where there is no estimate, and a graph of the same name that an
  * earlier run left in memory is dropped (a file on disk is left as it is). A figure with a
  * level that has no estimate (an omitted level: for a dose matrix, wooldid_cfxfig's 2), and
  * any figure with both bounds at some level and an estimate without them at another, breaks
  * the line at each level without an estimate and the band at each level without both bounds
  * (cmissing(n)), and draws a capped spike for a level whose interval has no neighbouring
  * interval to form a band with. That layer, restricted by its own if, gets a serset of its
  * own; it comes first so that the serset the band and the line share stays the figure's last
  * one. A dose level that is a structural zero is drawn as a point at 0 with no band
  * (wooldid_cfxsz), and the plot data hold that 0. Any other figure (an estimate at every
  * level, and both bounds at every level or at none) is the plain band and line.
  * dataonly builds the plot dataset and writes <saveplots>_cfx.dta without drawing or saving
  * any graph. It is for the analytic path, where marginsplot has already drawn the figures and
  * saved the .gph files, and only the plot-data file is left to write.
  * mixed is the analytic path's other call: it draws (and saves under saveplots()) only the dose
  * matrices that mix at least two estimated levels with omitted ones, which the worker left
  * undrawn because marginsplot would show each omitted level as a point at 0, and writes no
  * data file. its first scan also drops the same-named graph of each plot that gets no
  * figure, as the engine call does; the figures marginsplot drew are kept. dataonly drops none
  syntax [, SAVEplots(name) replace dataonly mixed]
  if "`e(wdid_replayv)'" != "3" {
    dis as error "{p 0 4 2}Error: wooldid_cfxplots is internal to wooldid and needs stored wooldid estimation results in e() to function.{p_end}"
    exit 301
  }
  local mats `e(wdid_cfxmats)'
  if "`mats'" == "" exit 0
  if "`mixed'" != "" {
    local wdmx 0
    foreach nm of local mats {
      cap confirm matrix e(`nm')
      if _rc != 0 continue
      tempname M
      matrix `M' = e(`nm')
      wooldid_cfxfig `M' `=cond(substr("`nm'", 1, 6) == "cfxame", "ame", "")'
      if `wdcfxfig' == 2 local wdmx 1
      * a plot the worker drew no figure for: a graph of its name from an earlier run is
      * dropped. those it drew with marginsplot (wdcfxfig 1) are kept
      if `wdcfxfig' == 0 cap graph drop `nm'
    }
    if !`wdmx' exit 0
  }
  qui frame
  local defaultframe `r(currentframe)'
  * the x-axis labels: the lattice variable's value labels when it has them (marginsplot
  * shows those), read here in the caller's frame before we leave it. the x-axis title is
  * the worker's when it posted one; when it posted none (a one-word lattice() and no
  * cfxlattice()), marginsplot titles the axis with the variable's label, else its name, so
  * that is read here too
  local latvar `e(wdid_cfxlatvar)'
  local vl
  local xt `"`e(wdid_cfxxt)'"'
  if "`latvar'" != "" {
    cap confirm variable `latvar'
    if _rc == 0 {
      local vl : value label `latvar'
      if `"`xt'"' == "" {
        local xtl : variable label `latvar'
        if `"`xtl'"' == "" local xtl `latvar'
        local xt xtitle(`"`xtl'"')
      }
    }
  }
  local levels
  foreach nm of local mats {
    cap confirm matrix e(`nm')
    if _rc != 0 continue
    foreach rt in `: rownames e(`nm')' {
      * regexs() must be read on a LATER line: a `=regexs(1)' on the regexm line itself is
      * macro-expanded before the match runs and returns the previous match
      if regexm("`rt'", "^lattice_([0-9]+)$") {
        local lv = regexs(1)
        local levels `levels' `lv'
      }
    }
  }
  local levels : list uniq levels
  local levels : list sort levels
  local xlab
  if "`levels'" != "" {
    local xlab xlabel(
    foreach v of local levels {
      if "`vl'" != "" {
        local lbl : label `vl' `v', strict
        if `"`lbl'"' == "" local lbl `v'
        local xlab `xlab' `v' `"`lbl'"'
      }
      else local xlab `xlab' `v'
    }
    local xlab `xlab')
  }
  tempname pf af
  frame create `pf'
  frame create `af'
  frame change `pf'
  local k 0
  foreach nm of local mats {
    * `local ++k' MUST stay above the `cap confirm' / `continue' pair below. k indexes the
    * per-plot metadata e(wdid_cfxttl`k')/e(wdid_cfxytx`k'), which the worker posted BY
    * POSITION in e(wdid_cfxmats) (pairs laid down ame first, then att), so a matrix that
    * fails the confirm must still consume its index. Move the increment below the continue
    * - the obvious tidy-up - and every later figure inherits the previous entry's title and
    * y-title: a plot of the average marginal effects titled as the ATT, on a figure the
    * user will publish
    local ++k
    cap confirm matrix e(`nm')
    if _rc != 0 continue
    tempname M
    matrix `M' = e(`nm')
    local rn : rownames `M'
    local nr = rowsof(`M')
    local nc = colsof(`M')
    clear
    qui set obs `nr'
    qui gen str32 matname = "`nm'"
    qui gen double lattice = .
    qui gen double b = .
    qui gen double se = .
    qui gen double p = .
    qui gen double ll = .
    qui gen double ul = .
    forval r = 1/`nr' {
      local rt : word `r' of `rn'
      if regexm("`rt'", "^lattice_([0-9]+)$") {
        local lv = regexs(1)
        qui replace lattice = `lv' in `r'
      }
      qui replace b = `M'[`r', 1] in `r'
      * the cfx matrices are transposed margins r(table) blocks, so the columns are
      * b(1) se(2) t(3) pvalue(4) ll(5) ul(6) - column 3 is skipped here because the plot
      * has no use for the t. This is a WHOLE-MATRIX shape test, not a per-row condition:
      * the worker sets cfxmatendpoint to 1 under cfxplotnose or fastnose, and then the
      * matrix is one column wide and se/p/ll/ul are missing for every row. The header's
      * "rows without both bounds plot as points only" describes the per-row path and does
      * not cover this one
      if `nc' >= 6 {
        qui replace se = `M'[`r', 2] in `r'
        qui replace p = `M'[`r', 4] in `r'
        qui replace ll = `M'[`r', 5] in `r'
        qui replace ul = `M'[`r', 6] in `r'
      }
    }
    * a structural-zero dose level is drawn as the event-study figures draw one (wooldid_cfxsz)
    if substr("`nm'", 1, 6) == "cfxame" wooldid_cfxsz `M' `nm'
    * LOAD-BEARING, not tidying: twoway's connected/line/rarea join points in DATASET
    * ORDER, not in x order (see the same sort before each event-study twoway)
    sort lattice
    qui count if ll < . & ul < . & b < .
    local band = r(N) > 0
    qui count if b < . & !(ll < . & ul < .)
    local wdnob = r(N)
    qui count if b >= .
    local wdnoe = r(N)
    wooldid_cfxfig `M' `=cond(substr("`nm'", 1, 6) == "cfxame", "ame", "")'
    local hasb = (`wdcfxfig' > 0)
    * no figure: a graph of this name left in memory by an earlier run is dropped (engine
    * paths; the mixed call does it in its scan above, the dataonly call never)
    if !`hasb' & "`dataonly'`mixed'" == "" cap graph drop `nm'
    if "`mixed'" != "" local hasb = (`wdcfxfig' == 2 & substr("`nm'", 1, 6) == "cfxame")
    local ttl `"`e(wdid_cfxttl`k')'"'
    local ytx `"`e(wdid_cfxytx`k')'"'
    * a figure with an omitted level (a dose figure mixing estimated and omitted levels is one),
    * or with an interval at some level and an estimate without one at another (see the
    * header): the capped spikes are for the rows with both bounds whose neighbours in lattice
    * order have no bounds
    if "`dataonly'" == "" & `hasb' & (`wdnoe' > 0 | (`band' & `wdnob' > 0)) {
      local wdcap
      local wdiso ll < . & ul < . & !(ll[_n-1] < . & ul[_n-1] < .) & !(ll[_n+1] < . & ul[_n+1] < .)
      qui count if `wdiso'
      if r(N) > 0 local wdcap (rcap ll ul lattice if `wdiso', color(navy%50))
      if `band' twoway `wdcap' (rarea ll ul lattice, color(navy%50) cmissing(n)) (connected b lattice, color(navy) cmissing(n)), `xt' `xlab' ytitle(`"`ytx'"') title(`"`ttl'"') scale(.85) legend(off) name("`nm'", replace)
      else twoway (connected b lattice, color(navy) cmissing(n)), `xt' `xlab' ytitle(`"`ytx'"') title(`"`ttl'"') scale(.85) legend(off) name("`nm'", replace)
    }
    else if "`dataonly'" == "" & `hasb' {
      if `band' twoway (rarea ll ul lattice, color(navy%50)) (connected b lattice, color(navy)), `xt' `xlab' ytitle(`"`ytx'"') title(`"`ttl'"') scale(.85) legend(off) name("`nm'", replace)
      else twoway (connected b lattice, color(navy)), `xt' `xlab' ytitle(`"`ytx'"') title(`"`ttl'"') scale(.85) legend(off) name("`nm'", replace)
    }
    if "`saveplots'" != "" & "`dataonly'" == "" & `hasb' qui graph save "`saveplots'_`nm'.gph", `replace'
    if "`saveplots'" != "" & "`mixed'" == "" {
      tempfile part
      qui save `part'
      frame `af' {
      * the `cap' here has no stated cause and no realistic one: every part file is built
      * by the same seven gen statements above (str32 matname plus six doubles), so the
      * parts are structurally identical. If an append ever did fail, this whole plot's rows
      * would be missing from <saveplots>_cfx.dta with no message and no rc - which is the
      * silent no-op the shell's analytic twin of this write explicitly refuses (it uses
      * `cap noi' and prints a caution). Left as is: bringing it under the
      * same rule would change behaviour
        cap append using `part'
      }
    }
  }
  if "`saveplots'" != "" & "`mixed'" == "" {
    frame `af' {
      qui save "`saveplots'_cfx.dta", `replace'
    }
  }
  frame change `defaultframe'
  frame drop `pf'
  frame drop `af'
end

* the horizons a subgroup's event study dropped, planted as rows of its plot dataset so the
* figure does not draw its line and band straight across them. Called by wooldid_esplots on a
* subgroup's plot dataset, before the reference row is planted, for each event-study family the
* subgroup table has rows for. pool() is the full-sample results matrix: a horizon of the
* full-sample family that the subgroup family lacks is planted. For a dose family, when the
* subgroup's att family (att_it for ame_it) has an estimate there, the dose call had that horizon
* too (the two calls share the subpopulation) and the subgroup table dropped it on margins'
* omission marker: every dose-slope term it sums was dropped, a structural zero. Any other such
* horizon, and every such horizon of an att family, is a gap: a row with no estimate, marked
* __wdesgaprow so that wooldid_esgap draws the figure broken there. The dose families are done
* first, so a gap planted in an att family is never read as an att estimate. The caller drops the
* marker before the data are saved; the planted rows stay in the saved data, which hold what the
* figure drew
cap prog drop wooldid_esplant
prog def wooldid_esplant
version 16.0
  syntax , pool(name)
  local wdpc = colnumb(`pool', "relyr")
  if `wdpc' >= . exit
  local wdpeq : roweq `pool'
  foreach wdpf in ES_ame ES_ame_it ES_att ES_att_it {
    qui count if rownamesvar == "`wdpf'"
    if r(N) == 0 continue
    * a dose family's att partner; an att family has none
    local wdpa
    if "`wdpf'" == "ES_ame" local wdpa ES_att
    if "`wdpf'" == "ES_ame_it" local wdpa ES_att_it
    forval wdpr = 1/`=rowsof(`pool')' {
      if "`: word `wdpr' of `wdpeq''" != "`wdpf'" continue
      local wdph = `pool'[`wdpr', `wdpc']
      if `wdph' >= . continue
      qui count if rownamesvar == "`wdpf'" & relyr == `wdph'
      if r(N) > 0 continue
      local wdpz 0
      if "`wdpa'" != "" {
        qui count if rownamesvar == "`wdpa'" & relyr == `wdph' & estimate < .
        local wdpz = (r(N) > 0)
      }
      qui set obs `=_N + 1'
      qui replace rownamesvar = "`wdpf'" in l
      qui replace relyr = `wdph' in l
      qui replace postperiod = relyr >= 0 in l
      * the structural-zero branch: drawn as the full-sample figure draws a structural zero, a
      * point at 0 joined by the line, with no band. Without these two lines it is a gap like
      * any other dropped horizon
      if `wdpz' qui replace estimate = 0 in l
      if `wdpz' continue
      cap gen byte __wdesgaprow = 0
      qui replace __wdesgaprow = 1 in l
    }
  }
end

* the event-study figures' broken drawing, the treatment wooldid_cfxplots gives a cfx figure
* with an interval at some level and an estimate without one at another (see its header).
* Called by wooldid_esplots for one family (the row equation fam) on its plot dataset, which
* holds every family's rows and the planted reference row(s), sorted by relyr. It sets the
* caller's wdesgap to 1 when some row of the family has an estimate and both bounds and another
* has an estimate without both bounds or is a planted gap row (wooldid_esplant) (else 0): that
* figure's line and band are drawn with
* cmissing(n), so the band stops at each horizon without both bounds instead of running across
* it. wdescap is the capped-spike layer for the family's rows with both bounds whose
* neighbours, among the figure's rows in relyr order, have none (empty when there is none),
* followed, when the family's simultaneous band (wooldid_esbandv's __wdsblo/__wdsbhi) covers
* one of those rows, by a dashed capped spike of that band at those rows. The reference row(s)
* count as rows with both bounds there, since the band runs to their 0/0, and get no capped
* spike of their own; they are not counted in the test for wdesgap, so a
* family with no interval anywhere keeps the plain figure. Nothing is sorted, since the order
* the caller's sort left among tied rows is the saved data's, and no variable is created unless
* a capped spike is drawn: then __wdesiso marks its rows, and the caller drops it after the
* figure, before the data are saved
cap prog drop wooldid_esgap
prog def wooldid_esgap
version 16.0
  args fam
  c_local wdesgap 0
  c_local wdescap
  cap drop __wdesiso
  qui count if rownamesvar == "`fam'" & estimate < . & lb < . & ub < .
  if r(N) == 0 exit
  * a planted gap row (wooldid_esplant) breaks the figure too
  local wdgr
  cap confirm variable __wdesgaprow
  if _rc == 0 local wdgr | (rownamesvar == "`fam'" & __wdesgaprow == 1)
  qui count if (rownamesvar == "`fam'" & estimate < . & !(lb < . & ub < .)) `wdgr'
  if r(N) == 0 exit
  c_local wdesgap 1
  * the figure's rows in relyr order, and whether each has both bounds
  qui levelsof relyr if rownamesvar == "reference" | rownamesvar == "`fam'", local(wdrl)
  local wdhb
  foreach v of local wdrl {
    qui count if (rownamesvar == "reference" | rownamesvar == "`fam'") & relyr == `v' & lb < . & ub < .
    local wdhb `wdhb' `=(r(N) > 0)'
  }
  local wdn : word count `wdrl'
  local wdiso
  forval j = 1/`wdn' {
    if !`: word `j' of `wdhb'' continue
    if `j' > 1 {
      if `: word `=`j'-1' of `wdhb'' continue
    }
    if `j' < `wdn' {
      if `: word `=`j'+1' of `wdhb'' continue
    }
    local wdiso `wdiso' `: word `j' of `wdrl''
  }
  if "`wdiso'" == "" exit
  qui gen byte __wdesiso = 0
  foreach v of local wdiso {
    qui replace __wdesiso = 1 if rownamesvar == "`fam'" & relyr == `v' & lb < . & ub < .
  }
  qui count if __wdesiso
  if r(N) == 0 {
    drop __wdesiso
    exit
  }
  local wdcap (rcap lb ub relyr if __wdesiso, color(navy%50))
  * the simultaneous band at those horizons, where the dashed pair has no neighbour to join:
  * a dashed capped spike in the dashed pair's style, after the pointwise one
  cap confirm variable __wdsblo __wdsbhi
  if _rc == 0 {
    qui count if __wdesiso & __wdsblo < . & __wdsbhi < .
    if r(N) > 0 local wdcap `wdcap' (rcap __wdsblo __wdsbhi relyr if __wdesiso, lpattern(dash) lcolor(navy))
  }
  c_local wdescap `wdcap'
end

* the footnote of an event-study figure: wdesnote is a twoway note() naming the interval the
* figure shades (lb ub), at the level in e(level), or empty. Called by wooldid_esplots and
* wooldid_esptp for one family (the row equation fam). With band, the figure also draws the
* family's simultaneous band as a dashed pair (wooldid_esbandv's layer), and the note names both,
* the shaded interval first; the band is at the interval's level, so its level is not repeated.
* Empty under noplotnote, and when no row of the family has both bounds (fastnose without
* randinf(), say), so a figure that draws no interval names none
cap prog drop wooldid_esnote
prog def wooldid_esnote
version 16.0
  syntax , fam(string) [band NOPLOTNOTE]
  c_local wdesnote
  if "`noplotnote'" != "" exit
  qui count if rownamesvar == "`fam'" & lb < . & ub < .
  if r(N) == 0 exit
  local wdnl = strofreal(e(level))
  if "`e(ri_method)'" != "" local wdnt `wdnl'% randomization inference interval
  else if "`e(boot_method)'" != "" {
    local wdnb = cond("`e(boot_method)'" == "bayes", "Bayesian bootstrap", "bootstrap")
    if "`e(boot_citype)'" == "bc" local wdnb bias-corrected `wdnb'
    else if "`e(boot_citype)'" == "bca" local wdnb bias-corrected and accelerated `wdnb'
    else if "`e(boot_citype)'" == "wald" local wdnb `wdnb' standard error
    else local wdnb percentile `wdnb'
    local wdnt `wdnl'% confidence interval - `wdnb'
  }
  else local wdnt `wdnl'% confidence interval
  if "`band'" != "" local wdnt Shaded: `wdnt'; dashed: simultaneous band
  c_local wdesnote note("`wdnt'")
end

cap prog drop wooldid_esplots
prog def wooldid_esplots
version 16.0
  syntax [, SAVEplots(name) replace NOPLOTNOTE]
  * guard the hand-call surface: without a posted wooldid result, the body would die
  * later inside its own tempname frame with a misleading "relyr not found" (an absent
  * e() matrix silently reads as a 1x1 missing scalar), stranding a caller who typed
  * this directly from a non-default frame in the default frame
  * exact-match on the replay contract version, mirroring the wooldid_display gate
  if "`e(wdid_replayv)'" != "3" {
    dis as error "{p 0 4 2}Error: wooldid_esplots is internal to wooldid and needs stored wooldid estimation results in e() to function.{p_end}"
    exit 301
  }
  cap confirm matrix e(wdidmainresults)
  if _rc != 0 {
    dis as error "{p 0 4 2}Error: compatible stored results not found.{p_end}"
    exit 301
  }
  qui frame
  local defaultframe `r(currentframe)'

  * rehydrate what the plot code reads from e()
  local y `e(depvar)'
  local esrelativeto `e(wdid_esrel)'
  local timetrends `e(wdid_timetrends)'
  local contreatelasticitytype `e(wdid_cetype)'
  local poisson `e(wdid_poisson)'
  local subgroups `e(wdid_sgvar)'
  local sglist `e(wdid_sglist)'
  local esfixedbaseperiod
  if "`e(estimate_type)'" == "fixed_reference_period" local esfixedbaseperiod esfixedbaseperiod
  tempname wdidpooled
  matrix `wdidpooled' = e(wdidmainresults)



    * this creates and enters a frame where we will produce graphs using wdidpooled and similar for sgs
    tempname __wooldidframe
    frame create `__wooldidframe'
    frame change `__wooldidframe'
    qui svmat double `wdidpooled', names(col)
    * the pointwise interval columns are read by NAME below, under the working names lb/ub.
    * The table names them lb<level>/ub<level> (lb<level>_ri/ub<level>_ri under randinf()), and
    * under simultaneousbands it also carries the band columns lb<level>_sb/ub<level>_sb, which
    * the figures draw from e(esband_*) instead and the saved data leave out: those are dropped
    * first, so that the one column whose name starts lb (ub) is the pointwise one, and it is
    * renamed, with the table's own name kept for the saved data. Plain names, so that they
    * survive into the sersets of a saved .gph
    cap drop *_sb
    local wdes_lbname
    local wdes_ubname
    cap ds lb*
    if _rc == 0 & wordcount("`r(varlist)'") == 1 {
      local wdes_lbname `r(varlist)'
      rename `r(varlist)' lb
    }
    cap ds ub*
    if _rc == 0 & wordcount("`r(varlist)'") == 1 {
      local wdes_ubname `r(varlist)'
      rename `r(varlist)' ub
    }
    qui gen rownamesvar = ""
    local names : roweq `wdidpooled'
    forvalues i=1/`: word count `names'' {
      qui replace rownamesvar=`"`: word `i' of `names''"' in `i'
    }
    * THE FIGURE LIST IS DECIDED HERE, and it must be decided BEFORE the reference row is
    * planted below. rownamesvar holds the row equations of e(wdidmainresults), whose ES_
    * families are exactly ES_att, ES_att_it, ES_ame, ES_ame_it; non-event-study rows carry
    * a missing relyr and are what this drop removes. The planted reference observation is
    * given rownamesvar == "reference" precisely so the restriction inside each twoway puts
    * the shared zero on every family's figure - plant it above this glevelsof and
    * "reference" becomes a graph type in its own right, and wooldid draws a fifth
    * one-point figure and saves it under the user's saveplots stem
    qui drop if relyr == .
    qui glevelsof(rownamesvar), clean local(graphtypes)
    qui gen postperiod =  relyr >= 0
    keep   postperiod relyr  estimate lb ub rownamesvar

    * add the pre treatment observation / reference period
    if "`esfixedbaseperiod'" == "" {
      local newN = _N + 1
      qui gstats sum relyr, meanonly
      local max = r(max)
      local min = r(min)
      local initialflagt = r(min) - 1
      qui set obs `newN'
      qui replace relyr = `initialflagt' if _n == _N
      qui replace lb = 0 if _n == _N
      qui replace ub = 0 if _n == _N
      qui replace estimate = 0 if _n == _N
      qui replace rownamesvar = "reference" if _n == _N
      * TWO IDENTIFICATION RESTRICTIONS ARE BEING DRAWN AS DATA. Under the pooled
      * reference there is no single omitted period at all - the comparison period is a
      * cohort-specific pool of pre-periods, which is why pretrendtest() is refused there -
      * so this branch parks one zero at an invented position (min - 1) and labels it with a
      * bare asterisk rather than a number. The esfixedbaseperiod branch below plants ONE
      * zero normally and TWO under timetrends (at esrelativeto and esrelativeto - 1),
      * because a linear trend costs a second normalization: those horizons are zero by
      * construction, not by estimation. Without this, a reader takes the zeros for
      * estimates that happened to come out at zero with zero width.
      * SYNTAX NOTE: `xlabel(' is opened on this line and not closed until the `local
      * xlabelstarter `xlabelstarter' )' several statements below - the indented forval
      * between them is a sequential append to the same macro, not a nested block. Stata
      * locals store raw text, so the unbalanced "(" is legal. Reindent, reorder or return
      * early out of that stretch and the twoway call ships with an unterminated xlabel(
      * and an r(198) that points nowhere near the edit
      local xlabelstarter xlabel(`initialflagt' "*"
        forval xlabeltick = `min'(1)`max' {
          local xlabelstarter `xlabelstarter' `xlabeltick' "`xlabeltick'"
        }
        local xlabelstarter `xlabelstarter' )

    }
    else{
      qui   gstats sum relyr, meanonly
      local max = r(max)
      local min = r(min)
      local newN = _N + 1
			if "`timetrends'" == "timetrends" local ++newN
      qui set obs `newN'
			qui replace relyr = `esrelativeto' if _n == _N
			if "`timetrends'" == "timetrends" qui replace relyr = `esrelativeto' - 1 if _n == _N - 1
      qui replace lb = 0 if _n == _N
      qui replace ub = 0 if _n == _N
      qui replace estimate = 0 if _n == _N
			qui replace rownamesvar = "reference" if _n == _N
			if "`timetrends'" == "timetrends" qui replace lb = 0 if _n == _N -1
			if "`timetrends'" == "timetrends" qui replace ub = 0 if _n == _N -1
			if "`timetrends'" == "timetrends" qui replace estimate = 0 if _n == _N -1
			if "`timetrends'" == "timetrends" qui replace rownamesvar = "reference" if _n == _N - 1
			if `esrelativeto' < `min' local min `esrelativeto'
			if "`timetrends'" == "timetrends" if `esrelativeto' -1  < `min' local min = `esrelativeto' - 1
      local xlabelstarter xlabel(
        forval xlabeltick = `min'(1)`max' {
          local asterisk
					if `xlabeltick' == `esrelativeto' local asterisk *
					if "`timetrends'" == "timetrends" & `xlabeltick' == `esrelativeto' -1 local asterisk *
          local xlabelstarter `xlabelstarter' `xlabeltick' "`xlabeltick'`asterisk'"
        }
        local xlabelstarter `xlabelstarter' )
    }
    sort  relyr


    local xlineinserter
    qui   gstats sum relyr, meanonly
    if r(min) < 0 local xlineinserter xline(-0.5,   lpattern(dash) lcolor(black))

    * inject elasticity info
    local elasinj Effects
    * under poisson the att rows are differences in the linear index: the full-sample axis says
    * so, as the main table's title does; the subgroup plots below use plain Effects, as the
    * subgroup tables' titles do
    if "`poisson'" == "poisson" local elasinj Effects (log points)
    * the AME plots (no contreat() test needed: they exist only with it). The dyex operator is
    * named as the worker's Ceffecttype names it, on every AME plot; the default dydx takes the
    * att wording: elasinj2 on the full-sample plots, elasinj2sg on the subgroup plots
    local elasinj2sg Effects
    if "`contreatelasticitytype'" == "dyex" local elasinj2sg = cond("`poisson'" == "poisson", "Elasticities (dyex)", "Semi-elasticities (dyex)")
    local elasinj2 = cond("`contreatelasticitytype'" == "dyex", "`elasinj2sg'", "`elasinj'")

    * the families whose expected event study after pre-testing is posted (pretrendtest()) get a
    * second figure right after their main one, and its data a file of their own (wooldid_esptp)
    local wdptpf
    foreach graph in `graphtypes' {
      cap confirm matrix e(roth_path_`=subinstr("`graph'", "ES_", "", 1)')
      if _rc == 0 local wdptpf `wdptpf' `graph'
    }

    * generate and save the actual graphs; then save the data
    foreach graph in `graphtypes' {
      local graphtext = subinstr("`graph'","ES_","",.)
      local att_it_text ATT_it `elasinj'
      local att_text ATT `elasinj'
      local ame_it_text AME_it `elasinj2'
      local ame_text AME `elasinj2'
      * the simultaneous band, drawn as a dashed pair over the pointwise shading when
      * simultaneousbands stored one for this family. `wdsblayer' is empty otherwise, so the twoway
      * command below gains no extra layer on any other run
      local wdsblayer
      wooldid_esbandv , fam(`graphtext')
      * a family with an interval at some horizon and an estimate without one at another is drawn
      * broken, its capped spikes first (wooldid_esgap); any other figure keeps the plain command
      wooldid_esgap `graph'
      * the footnote naming the shaded interval, and the band when one is drawn (wooldid_esnote),
      * after the figure's first option
      wooldid_esnote , fam(`graph') `=cond(`"`wdsblayer'"' != "", "band", "")' `noplotnote'
      local wdxl `xlineinserter'
      if `"`wdesnote'"' != "" local wdxl `xlineinserter' `wdesnote'
      if `wdesgap' {
        local wdsblayer : subinstr local wdsblayer "lcolor(navy))" "lcolor(navy) cmissing(n))"
        twoway `wdescap' (connected estimate relyr, color(navy) cmissing(n)) (rarea lb ub relyr,color(navy%50) cmissing(n)) `wdsblayer' if (rownamesvar =="reference" | rownamesvar=="`graph'")  , `wdxl' xtitle("Time Relative to Time of Initial Treatment") ytitle("``graphtext'_text' on `y' by Horizon") legend(off)   name(`graphtext'_fullmodel, replace) `xlabelstarter'
      }
      else twoway (connected estimate relyr, color(navy)) (rarea lb ub relyr,color(navy%50)) `wdsblayer' if (rownamesvar =="reference" | rownamesvar=="`graph'")  , `wdxl' xtitle("Time Relative to Time of Initial Treatment") ytitle("``graphtext'_text' on `y' by Horizon") legend(off)   name(`graphtext'_fullmodel, replace) `xlabelstarter'
      cap drop __wdesiso
      if "`saveplots'" != "" qui graph save "`saveplots'_`graph'.gph", `replace'
      if `: list graph in wdptpf' wooldid_esptp , fam(`graph') sp(`saveplots') `replace' `noplotnote' o(`xlineinserter' xtitle("Time Relative to Time of Initial Treatment") ytitle("``graphtext'_text' on `y' by Horizon") `xlabelstarter')
    }
    * the band columns are working variables: the endpoints are exported through
    * e(esband_*), and dropping them here keeps saveplots' saved data as it was
    cap drop __wdsblo
    cap drop __wdsbhi


    if "`saveplots'" != "" {
      * the saved data keep the table's own interval names: the lb/ub working names above
      * serve the twoway calls only
      if "`wdes_lbname'" != "" rename lb `wdes_lbname'
      if "`wdes_ubname'" != "" rename ub `wdes_ubname'
      qui save "`saveplots'_ES.dta", `replace'
      if "`wdptpf'" != "" wooldid_esptp , fam(`wdptpf') sp(`saveplots') `replace' save
    }
    clear

    * repeat by SG if appropriate
    if "`subgroups'" != "" {
      foreach sgcase in `sglist' {
        tempname wdidsgmat
        matrix `wdidsgmat' = e(wdidsgresults_`sgcase')
        qui svmat double `wdidsgmat', names(col)
        cap drop *_sb
        local wdes_lbname
        local wdes_ubname
        cap ds lb*
        if _rc == 0 & wordcount("`r(varlist)'") == 1 {
          local wdes_lbname `r(varlist)'
          rename `r(varlist)' lb
        }
        cap ds ub*
        if _rc == 0 & wordcount("`r(varlist)'") == 1 {
          local wdes_ubname `r(varlist)'
          rename `r(varlist)' ub
        }
        qui gen rownamesvar = ""
        local names : roweq `wdidsgmat'
        forvalues i=1/`: word count `names'' {
          qui replace rownamesvar=`"`: word `i' of `names''"' in `i'
        }
        qui drop if relyr == .
        qui glevelsof(rownamesvar), clean local(graphtypes)
        qui gen postperiod =  relyr >= 0
        keep  rownamesvar postperiod relyr  estimate lb ub
        * the horizons the subgroup table dropped (wooldid_esplant)
        wooldid_esplant , pool(`wdidpooled')

        * add the pre treatment observation
        if "`esfixedbaseperiod'" == "" {
          local newN = _N + 1
          qui   gstats sum relyr, meanonly
          local max = r(max)
          local min = r(min)
          local initialflagt = r(min) - 1
          qui set obs `newN'
          qui replace relyr = `initialflagt' if _n == _N
          qui replace lb = 0 if _n == _N
          qui replace ub = 0 if _n == _N
          qui replace estimate = 0 if _n == _N
          qui replace rownamesvar = "reference" if _n == _N

          local xlabelstarter xlabel(`initialflagt' "*"
            forval xlabeltick = `min'(1)`max' {
              local xlabelstarter `xlabelstarter' `xlabeltick' "`xlabeltick'"
            }
            local xlabelstarter `xlabelstarter' )
        }
        else{
          qui   gstats sum relyr, meanonly
          local max = r(max)
          local min = r(min)
          local newN = _N + 1
					if "`timetrends'" == "timetrends" local ++newN
          qui set obs `newN'
          qui replace relyr = `esrelativeto' if _n == _N
					if "`timetrends'" == "timetrends" qui replace relyr = `esrelativeto' - 1 if _n == _N - 1
					qui replace lb = 0 if _n == _N
          qui replace ub = 0 if _n == _N
          qui replace estimate = 0 if _n == _N
					qui replace rownamesvar = "reference" if _n == _N
					if "`timetrends'" == "timetrends" qui replace lb = 0 if _n == _N -1
          if "`timetrends'" == "timetrends" qui replace ub = 0 if _n == _N -1
          if "`timetrends'" == "timetrends" qui replace estimate = 0 if _n == _N -1
					if "`timetrends'" == "timetrends" qui replace rownamesvar = "reference" if _n == _N - 1

          if `esrelativeto' < `min' local min `esrelativeto'
          if "`timetrends'" == "timetrends" if `esrelativeto' -1  < `min' local min = `esrelativeto' - 1
          local xlabelstarter xlabel(
            forval xlabeltick = `min'(1)`max' {
              local asterisk
							if `xlabeltick' == `esrelativeto' local asterisk *
							if "`timetrends'" == "timetrends" & `xlabeltick' == `esrelativeto' -1 local asterisk *
              local xlabelstarter `xlabelstarter' `xlabeltick' "`xlabeltick'`asterisk'"
            }
            local xlabelstarter `xlabelstarter' )
        }

        * LOAD-BEARING, not tidying: twoway's connected/line/rarea join points in DATASET
        * ORDER, not in x order. The reference observation was appended as the LAST
        * observation but sits at the far LEFT of the axis, so without this sort the line
        * runs left to right across the estimates and then doubles back to the reference
        * point, and the rarea shading self-intersects - a wrong-looking, error-free figure
        sort relyr
        foreach graph in `graphtypes' {
          local graphtext = subinstr("`graph'","ES_","",.)
          local att_it_text ATT_it Effects
          local att_text ATT Effects
          local ame_it_text AME_it `elasinj2sg'
          local ame_text AME `elasinj2sg'
          * the subgroup family's own simultaneous band
          local wdsblayer
          wooldid_esbandv , fam(`graphtext') sfx(_s`sgcase')
          * drawn broken as the full-sample figures are (wooldid_esgap)
          wooldid_esgap `graph'
          wooldid_esnote , fam(`graph') `=cond(`"`wdsblayer'"' != "", "band", "")' `noplotnote'
          local wdxl `xlineinserter'
          if `"`wdesnote'"' != "" local wdxl `xlineinserter' `wdesnote'
          if `wdesgap' {
            local wdsblayer : subinstr local wdsblayer "lcolor(navy))" "lcolor(navy) cmissing(n))"
            twoway `wdescap' (connected estimate relyr, color(navy) cmissing(n)) (rarea lb ub relyr,color(navy%50) cmissing(n)) `wdsblayer' if (rownamesvar =="reference" | rownamesvar=="`graph'")  , `wdxl' xtitle("Time Relative to Time of Initial Treatment") ytitle("``graphtext'_text' on `y' by Horizon") legend(off)   name(`graphtext'_sg`sgcase', replace) `xlabelstarter'   title("`subgroups' == `sgcase'")
          }
          else twoway (connected estimate relyr, color(navy)) (rarea lb ub relyr,color(navy%50)) `wdsblayer' if (rownamesvar =="reference" | rownamesvar=="`graph'")  , `wdxl' xtitle("Time Relative to Time of Initial Treatment") ytitle("``graphtext'_text' on `y' by Horizon") legend(off)   name(`graphtext'_sg`sgcase', replace) `xlabelstarter'   title("`subgroups' == `sgcase'")
          cap drop __wdesiso
          if "`saveplots'" != "" qui graph save "`saveplots'_`graph'_sg`sgcase'.gph", `replace'
        }
        cap drop __wdsblo
        cap drop __wdsbhi
        cap drop __wdesgaprow

        if "`saveplots'" != "" {
          if "`wdes_lbname'" != "" rename lb `wdes_lbname'
          if "`wdes_ubname'" != "" rename ub `wdes_ubname'
          qui save "`saveplots'_ES_`subgroups'_`sgcase'.dta", `replace'
        }
        clear
      }
    }

    frame change `defaultframe'
    frame drop `__wooldidframe'
end

* the second event-study figure under pretrendtest(), for the family whose row equation fam() names
* (ES_<family>), drawn by wooldid_esplots right after that family's main figure when
* e(roth_path_<family>) is posted, from that matrix: the estimates and their interval as the
* main figure draws them (the pointwise interval shaded and, when e(esband_<family>) is stored, the
* simultaneous band as a dashed pair over it with no legend key, broken by wooldid_esgap's rule
* where a row has no interval,
* the reference period's zero and, under timetrends, the second zero the main figure plants at the
* period before it), and for each power level the hypothesized trend (dashed) and the expected path
* after passing the individual-coefficient pre-test (solid), one colour per level, legend on. o()
* carries the main figure's axis options. Named <family>_pretest; saveplots() writes
* <stem>_ES_<family>_pretest.gph. With save, fam() lists every family drawn and the plotted data
* are written to <stem>_ES_pretest.dta instead, one block of rows per family in that order, each
* labelled by its family (its zero rows too). wooldid_plotpre lists both files. Everything happens
* in a frame of its own and nothing is sorted (the path matrices are in relative-period order), so
* the caller's data, frame and sort order are untouched; the caller's frame is restored on an error
cap prog drop wooldid_esptp
prog def wooldid_esptp
version 16.0
  syntax , fam(string) [sp(string) replace o(string asis) save NOPLOTNOTE]
  local wdcf `c(frame)'
  local ref `e(wdid_esrel)'
  tempname wdwf wdP wdA wdZ
  frame create `wdwf'
  frame change `wdwf'
  cap noi {
    local q 0
    foreach g of local fam {
      local ++q
      matrix `wdP' = e(roth_path_`=subinstr("`g'", "ES_", "", 1)')
      local wdcn : colnames `wdP'
      * the second normalized period under timetrends, a zero as in the main figure
      if "`e(wdid_timetrends)'" == "timetrends" {
        local wdr0 .
        local wdr1 .
        forval r = 1/`=rowsof(`wdP')' {
          if `wdP'[`r', 1] == `ref' local wdr0 `r'
          if `wdP'[`r', 1] == `ref' - 1 local wdr1 `r'
        }
        if `wdr0' < . & `wdr1' >= . {
          matrix `wdZ' = J(1, colsof(`wdP'), .)
          forval c = 2/4 {
            matrix `wdZ'[1, `c'] = 0
          }
          matrix `wdZ'[1, 1] = `ref' - 1
          if `wdr0' == 1 matrix `wdP' = `wdZ' \ `wdP'
          else matrix `wdP' = `wdP'[1..`=`wdr0' - 1', 1...] \ `wdZ' \ `wdP'[`wdr0'..., 1...]
        }
      }
      matrix `wdP' = J(rowsof(`wdP'), 1, `q'), `wdP'
      matrix `wdA' = nullmat(`wdA') \ `wdP'
    }
    matrix colnames `wdA' = __wdfam `wdcn'
    qui svmat double `wdA', names(col)
    qui gen rownamesvar = ""
    forval r = 1/`q' {
      qui replace rownamesvar = "`: word `r' of `fam''" if __wdfam == `r'
    }
    drop __wdfam
    order rownamesvar
    if "`save'" != "" qui save "`sp'_ES_pretest.dta", `replace'
    else {
      qui replace rownamesvar = "reference" if relyr == `ref' | ("`e(wdid_timetrends)'" == "timetrends" & relyr == `ref' - 1)
      * the band as the main figure draws it, a dashed pair over the shaded interval, when stored
      local wdsblayer
      wooldid_esbandv , fam(`=subinstr("`fam'", "ES_", "", 1)')
      wooldid_esgap `fam'
      wooldid_esnote , fam(`fam') `=cond(`"`wdsblayer'"' != "", "band", "")' `noplotnote'
      if `"`wdesnote'"' != "" local o `"`o' `wdesnote'"'
      local wdcm
      if `wdesgap' local wdcm cmissing(n)
      if `wdesgap' local wdsblayer : subinstr local wdsblayer "lcolor(navy))" "lcolor(navy) cmissing(n))"
      * the layers before the trend lines: wooldid_esgap's capped spikes, the estimate, the interval
      local wdly = 2 + (length(`"`wdescap'"') - length(subinstr(`"`wdescap'"', "(rcap", "", .)))/5
      local wdcols maroon dkorange forest_green purple teal cranberry
      local wdord `=`wdly' - 1' "Estimate"
      * the band's dashed pair, when drawn, is the layer after the interval, with no legend key
      if `"`wdsblayer'"' != "" local ++wdly
      local wdln
      local q 0
      foreach c of local wdcn {
        if substr("`c'", 1, 7) != "trend_p" continue
        local lev = substr("`c'", 8, .)
        local ++q
        local col : word `=mod(`q' - 1, 6) + 1' of `wdcols'
        qui count if trend_p`lev' < .
        if r(N) > 0 {
          local ++wdly
          local wdln `wdln' (line trend_p`lev' relyr, lcolor(`col') lpattern(dash))
          local wdord `wdord' `wdly' "Trend (`lev'% power)"
        }
        cap confirm variable after_p`lev'
        if _rc == 0 {
          qui count if after_p`lev' < .
          if r(N) > 0 {
            local ++wdly
            local wdln `wdln' (line after_p`lev' relyr, lcolor(`col') lpattern(solid))
            local wdord `wdord' `wdly' "Expected after passing (`lev'% power)"
          }
        }
      }
      twoway `wdescap' (connected estimate relyr, color(navy) `wdcm') (rarea lb ub relyr, color(navy%50) `wdcm') `wdsblayer' `wdln', `o' legend(order(`wdord') cols(2) holes(2) position(6)) name(`=subinstr("`fam'", "ES_", "", 1)'_pretest, replace)
      if "`sp'" != "" qui graph save "`sp'_`fam'_pretest.gph", `replace'
    }
  }
  local wdrc = _rc
  frame change `wdcf'
  cap frame drop `wdwf'
  if `wdrc' exit `wdrc'
end

* saveplots() files checked before the replication loop, for the two engine branches of the
* shell. Under bootstrap() and randinf() the plots are drawn only after the loop, from the
* rewired e(), so without this check a file they cannot write would surface only once every
* replication had run, and the run would be lost to a name clash that risave() and
* bootsave() refuse up front. Called on
* the observed results, only when saveplots() is given without replace. It lists exactly the
* files the deferred wooldid_cfxplots and wooldid_esplots calls will write, by the rules those
* two programs name them with (keep the three in step), and runs Stata's own confirm new file on
* each, so the refusal is the same r(602) "file ... already exists" the late graph save or save
* printed, only before the replications. Listing the files rather than refusing any <stem>_*
* file keeps an unrelated file that merely shares the prefix from refusing a run that would
* succeed. The rewiring changes the cells of these matrices, not their rows, row equations or
* relyr column, and replaces a cfx matrix only where one exists, so the list read here from the
* observed results is the list written after the loop, except for the pretrendtest() figures,
* whose path is posted after the loop (listed by prediction, below). cfx(), es() and ptp() carry the
* shell's makecfxplots, makeplots and pretrendtest locals
cap prog drop wooldid_plotpre
prog def wooldid_plotpre
version 16.0
  syntax , stem(name) [cfx(string) es(string) ptp(string)]
  * wooldid_cfxplots: <stem>_<nm>.gph for each e(wdid_cfxmats) matrix that is posted and gets a
  * figure by wooldid_cfxfig's rule, then <stem>_cfx.dta
  if "`cfx'" != "" & "`e(wdid_cfxmats)'" != "" {
    foreach nm in `e(wdid_cfxmats)' {
      cap confirm matrix e(`nm')
      if _rc != 0 continue
      tempname wdM
      matrix `wdM' = e(`nm')
      wooldid_cfxfig `wdM' `=cond(substr("`nm'", 1, 6) == "cfxame", "ame", "")'
      if `wdcfxfig' > 0 confirm new file "`stem'_`nm'.gph"
    }
    confirm new file "`stem'_cfx.dta"
  }
  * wooldid_esplots, under the shell's own guard (horizons exist): <stem>_<family>.gph for each
  * event-study family, then <stem>_ES.dta, and per subgroup case the _sg<case>.gph and
  * _ES_<sgvar>_<case>.dta twins. A family is a row equation of the results matrix on a row
  * whose relyr is not ., which is what esplots' drop if relyr == . leaves it to draw. A matrix
  * or relyr column that is not there is skipped: esplots then fails after the loop as before
  if "`es'" == "makeplots" & strpos("`: colfullnames e(b)'", "ES_") > 0 {
    local sgs
    if "`e(wdid_sgvar)'" != "" local sgs `e(wdid_sglist)'
    tempname M
    forval k = 0/`: word count `sgs'' {
      if `k' == 0 {
        local mat wdidmainresults
        local gsfx
        local dta `stem'_ES.dta
      }
      else {
        local sg : word `k' of `sgs'
        local mat wdidsgresults_`sg'
        local gsfx _sg`sg'
        local dta `stem'_ES_`e(wdid_sgvar)'_`sg'.dta
      }
      cap confirm matrix e(`mat')
      if _rc != 0 continue
      matrix `M' = e(`mat')
      local c = colnumb(`M', "relyr")
      if `c' == . continue
      local eqs : roweq `M'
      local fams
      forval r = 1/`=rowsof(`M')' {
        if `M'[`r', `c'] != . local fams `fams' `: word `r' of `eqs''
      }
      local fams : list uniq fams
      foreach f of local fams {
        confirm new file "`stem'_`f'`gsfx'.gph"
      }
      confirm new file "`dta'"
      * the full-sample families' second figure (wooldid_esptp): <stem>_<family>_pretest.gph for each
      * family whose e(roth_path_*) is posted, then <stem>_ES_pretest.dta. Under bootstrap() the
      * path is posted only after the loop, so with pretrendtest() given (ptp()) every family with a
      * pre-treatment coefficient whose pooled estimate the run requests (its main:<family> row by
      * full name, wooldid_ptp's rule) is listed, including one whose path the run will not post
      if `k' == 0 {
        local pf 0
        local rq : rowfullnames `M'
        foreach f of local fams {
          local fn = subinstr("`f'", "ES_", "", 1)
          local pt 0
          cap confirm matrix e(roth_path_`fn')
          if _rc == 0 local pt 1
          cap confirm matrix e(b_es_`fn')
          if _rc == 0 & "`ptp'" != "" & `: list posof "main:`fn'" in rq' > 0 {
            if strpos(" `: colnames e(b_es_`fn')'", " pre") > 0 local pt 1
          }
          if `pt' {
            confirm new file "`stem'_`f'_pretest.gph"
            local pf 1
          }
        }
        if `pf' confirm new file "`stem'_ES_pretest.dta"
      }
    }
  }
end


*** mata worker for the iteffects extraction (name parse + table assembly; kept out
*** of wooldid_worker to conserve compiled-size headroom). the cap mata drop makes the
*** file safely re-loadable within a session (test runs, development reloads)
cap mata: mata drop wooldid_gtx()
mata:
void wooldid_gtx(string scalar gtiv, string scalar gttv, string scalar gttf,
                 string scalar rawname, string scalar sedname, real scalar gtmint,
                 real scalar gthstart, real scalar gthend, string scalar gtdfr,
                 string scalar outname, | real scalar gtlvl)
{
    real matrix cells, raw, out
    real matrix b, sed
    string matrix names
    string scalar pat
    real scalar j, r, q, df, g, tt, est, v, se, z, p, lb, ub, crit, n, gtvmx, gtnd
    names = st_matrixcolstripe("e(b)")[., 2]
    b = st_matrix("e(b)")
    sed = st_matrix(sedname)
    raw = st_matrix(rawname)
    pat = "^([0-9]+)\." + gtiv + "#([0-9]+)\." + gttv + "#1\." + gttf + "$"
    cells = J(0, 3, .)
    for (j = 1; j <= rows(names); j++) {
        if (regexm(names[j], pat)) cells = cells \ (strtoreal(regexs(1)), strtoreal(regexs(2)), j)
    }
    n = rows(cells)
    st_local("gtn", strofreal(n))
    st_local("gtndegen", "0")
    if (n == 0) return
    df = strtoreal(gtdfr)
    // the interval level (default 95 when the caller passes none)
    gtal = (args() >= 11 ? (100 - gtlvl)/200 : .025)
    gtlt = subinstr(strofreal(100 - 200*gtal, "%9.0g"), ".", "p", .)
    out = J(n, 15, .)
    // scale anchor for the degeneracy floor below - the largest cell variance on the stage-1
    // diagonal. One pass over the n cell columns (the table's own row count), with no pass
    // over the data.
    gtvmx = 0
    gtnd  = 0
    for (r = 1; r <= n; r++) {
        v = sed[1, cells[r, 3]]
        if (v < . & v > gtvmx) gtvmx = v
    }
    for (r = 1; r <= n; r++) {
        g = cells[r, 1]
        tt = cells[r, 2]
        j = cells[r, 3]
        est = b[1, j]
        v = sed[1, j]
        se = (v < . & v > 0) ? sqrt(v) : .
        // the help's "degenerate zero variances are always reported as missing, never zero" needs a
        // floor, not an exact-zero test. A rank-deficient sandwich - or an exactly fitting stage 1 -
        // leaves cancellation residue of order 1e-30 on the affected diagonal; it sqrt()s to ~1e-15
        // and would otherwise print as an ordinary row with a p of order 1e-45 and a zero-width
        // interval.
        // Two scale-free floors (an absolute floor is not equivariant in the units of y, and the
        // scale-metamorphic check y / 1000*y / y/1000 returns the identical scrub set under these):
        //   (a) se < 1e-10*|est| - wooldid's own IM degeneracy rule;
        //   (b) v <= 1e-12*max(cell variances) - the rank tolerance the eigenvalue screens use,
        //       which also catches a residue cell whose point estimate is itself ~0.
        // (a) is load-bearing on its own: when every cell is residue (a two-cluster design) the anchor
        // in (b) is residue too and (b) sees nothing.
        if (se < . & (se < 1e-10*abs(est) | v <= 1e-12*gtvmx)) {
            se   = .
            gtnd = gtnd + 1
        }
        p = lb = ub = .
        if (se < .) {
            z = est / se
            if (df < .) {
                p = 2 * ttail(df, abs(z))
                crit = invttail(df, gtal)
            }
            else {
                p = 2 * normal(-abs(z))
                crit = invnormal(1 - gtal)
            }
            lb = est - crit * se
            ub = est + crit * se
        }
        out[r, 1] = g
        out[r, 4] = tt - gtmint - 1
        out[r, 5] = est
        out[r, 6] = se
        out[r, 7] = p
        out[r, 8] = lb
        out[r, 9] = ub
        out[r, 10] = (tt >= gthstart & tt <= gthend)
        for (q = 1; q <= rows(raw); q++) {
            if (raw[q, 1] == g & raw[q, 2] == tt) {
                out[r, 2] = raw[q, 3]
                out[r, 3] = raw[q, 4]
                out[r, 11] = raw[q, 5]
                out[r, 12] = raw[q, 6]
                out[r, 13] = raw[q, 7]
                out[r, 14] = raw[q, 8]
                out[r, 15] = raw[q, 9]
                break
            }
        }
    }
    st_local("gtndegen", strofreal(gtnd))
    out = sort(out, (1, 4))
    st_matrix(outname, out)
    st_matrixcolstripe(outname, (J(15, 1, ""), ("i", "onset", "caltime", "relyr", "estimate", "se", "p", "lb" + gtlt, "ub" + gtlt, "inwindow", "nobs", "w_att", "w_att_it", "w_att_i", "w_att_itime")'))
}
end


*** fast-collapse degeneracy predicate (see wooldid_fcdeg) on the r() of the margins call
*** just issued: r(b)/r(V) hold the level margins, whose second half of columns are the
*** 1.targetflag margins the worker reads (the first half is the 0.targetflag base, always
*** omitted); r(V_vs), present after pwcompare, holds the pairwise contrasts likewise. At
*** relative tolerance tol the call is flagged when a second-half name carries an omission
*** marker; a second-half level variance is missing, all are zero, or one is <= tol x the
*** largest; the adjacent-difference contrast VCE of the second-half levels (the object
*** the subgroup-equality chain -test- acts on; skipped
*** for the event-study levels under `levels': those levels are contrasted by whatever
*** consumes e(V_es_*), which makes its own rank decision - the simultaneous band at 1e-12
*** of the largest eigenvalue, three orders tighter than tol - so
*** a residue-level direction is dropped identically whether the call ran collapsed or
*** on the full data, while a 1e-9 contrast test here would fire on every run whose
*** cluster count is below its horizon count, which is healthy and common) has its largest
*** eigenvalue <= tol x the largest level variance or its smallest <= tol x the larger of
*** its largest and the largest level variance; or a second-half pairwise variance is
*** missing or <= tol x the largest level variance.
*** Residue sits near 1e-16 and the smallest real subgroup contrast seen at 3.5e-5, so
*** tol = 1e-9 has about seven orders of headroom either side.
*** A nose call carries no r(V), and margins writes no omission marker under nose, so
*** there is nothing to screen: not flagged. Sets local fcdeg (0/1).
cap mata: mata drop wooldid_fcdegx()
mata:
void wooldid_fcdegx(real scalar tol, real scalar levels)
{
    real matrix V, C, L
    real colvector d, dv
    real rowvector ev
    string matrix cs
    real scalar K, j0, n, k, dmax
    string scalar why
    st_local("fcdeg", "0")
    V = st_matrix("r(V)")
    K = cols(V)
    if (K == 0) return
    j0 = floor(K/2) + 1
    n = K - j0 + 1
    // the marker lives in the r(b)/r(table) names (what the read-1 parse uses), never in r(V)'s
    cs = st_matrixcolstripe("r(b)")
    why = ""
    for (k=j0; k<=K; k++) {
        if (strpos(cs[k,2], "o.")) {
            why = "a subgroup margin that margins marks as not estimable"
            break
        }
    }
    d = diagonal(V)[|j0 \ K|]
    dmax = (hasmissing(d) ? . : max(d))
    if (why == "" & (dmax == . | dmax <= 0)) why = "subgroup margins with zero variance"
    if (why == "" & min(d) <= tol*dmax) why = "a subgroup margin whose variance is below " + strofreal(tol) + " of the largest one"
    if (why == "" & n >= 2 & !levels) {
        L = (I(n-1), J(n-1, 1, 0)) - (J(n-1, 1, 0), I(n-1))
        C = L * V[|j0, j0 \ K, K|] * L'
        C = (C + C') / 2
        ev = symeigenvalues(C)
        // the singular-direction floor is anchored to the level scale as well as to the
        // contrast scale: a rank-1 contrast VCE whose largest eigenvalue is itself ~1e-8 of
        // dmax passes the contrast-relative test alone
        if (max(ev) <= tol*dmax) why = "subgroup contrasts with zero variance"
        else if (min(ev) <= tol*max((dmax, max(ev)))) why = "a contrast among the subgroup margins lying in a numerically singular direction of the VCE"
    }
    if (why == "") {
        V = st_matrix("r(V_vs)")
        K = cols(V)
        if (K > 0) {
            j0 = floor(K/2) + 1
            dv = diagonal(V)[|j0 \ K|]
            if (hasmissing(dv)) why = "a pairwise subgroup contrast with missing variance"
            else if (min(dv) <= tol*dmax) why = "a pairwise subgroup contrast whose variance is below " + strofreal(tol) + " of the largest subgroup margin variance"
        }
    }
    if (why == "") return
    st_local("fcdeg", "1")
}
end


*** assignment generation for randomization inference. fills <assignname> (C x R,
*** frame row order) and c_locals: wdp_R, wdp_npd/wdp_nps (possible-assignment count,
*** double and string), wdp_caut0/1/2 (cautions), wdp_err (fatal message, caller raises)
cap mata: mata drop wooldid_rix()
cap mata: mata drop wooldid_rix_enum()
cap mata: mata drop wooldid_rix_msp()
mata:
void wooldid_rix(string scalar fr, string scalar onsv, string scalar strv,
                   real scalar reps, real scalar exact, string scalar assignname,
                   string scalar pname, string scalar lname)
{
    real matrix A
    real colvector ons, str, levels, v, us
    real scalar C, si, lnM, M, R, r, k, capexact, capwarn, oc, ns
    pointer(real colvector) colvector ix
    string scalar nps
    st_local("wdp_err", "")
    st_local("wdp_caut1", "")
    st_local("wdp_caut2", "")
    // the accumulator row that holds the observed assignment. 0 = "not an enumeration" - sampled
    // draws, and the randinf(probabilities) generator, which returns before the exact branch
    // below.
    st_local("wdp_obsrow", "0")
    string scalar curfr
    curfr = st_framecurrent()
    st_framecurrent(fr)
    ons = st_data(., onsv)
    str = st_data(., strv)
    st_framecurrent(curfr)
    C = rows(ons)
    st_local("wdp_caut0", "")
    if (pname != "" & rows(st_matrix(pname)) > 0) {
        wooldid_rixp(ons, st_matrix(pname), st_matrix(lname), reps, assignname)
        return
    }
    // possible-assignment count: product over strata of multiset-permutation counts
    lnM = 0
    for (si = 1; si <= rows(uniqrows(str)); si++) {
        v = select(ons, str :== uniqrows(str)[si])
        lnM = lnM + lnfactorial(rows(v))
        levels = uniqrows(v)
        for (k = 1; k <= rows(levels); k++) {
            lnM = lnM - lnfactorial(sum(v :== levels[k] :| (v :>= . :& levels[k] :>= .)))
        }
    }
    M = (lnM < 700 ? round(exp(lnM)) : .)
    if (lnM < 34) nps = strofreal(round(exp(lnM)), "%20.0f")
    else nps = strofreal(exp(lnM - floor(lnM/ln(10))*ln(10)), "%9.4f") + "e+" + strofreal(floor(lnM/ln(10)), "%3.0f")
    st_local("wdp_npd", strofreal(M, "%20.0f"))
    st_local("wdp_nps", strtrim(nps))
    // THREE OF THESE FIVE NUMBERS ARE ARITHMETIC, TWO ARE POLICY. Arithmetic: 700 is the
    // double-overflow guard (ln of the largest double is about 709.78), which is what makes
    // the count deliberately MISSING rather than +inf; 34 is the exact-integer boundary
    // (exp(34) is about 5.8e14, under 2^53), so below it round() and the %20.0f print are
    // lossless and above it the code must switch to the mantissa/exponent string; and
    // capexact is the machine limit rather than a taste, see below. Policy, and tunable:
    // capwarn is the slow-run warning and the 0.1*M below the sampling-overlap caution.
    //
    // capexact is the point where the machinery stops: Stata's limit on the rows of a matrix,
    // c(max_matdim) (65534 on Stata/MP, where J(65535,3) fails r(915)). The replication
    // accumulators are Stata matrices with one row per replication (`res' and `accname'
    // below), so an exact run of one assignment more would die with an opaque r(915) AFTER
    // paying for the whole enumeration. It is read from c() because the limit depends on the
    // Stata edition. The M >= . arm of the same test is the other unrunnable case - an
    // overflowed count leaves R missing, which neither the J(C, R, .) allocation nor the rep
    // loop can use.
    //
    // the randomization-inference draw matrices are posted up to c(max_matdim) COMPLETED replications,
    // the same limit, so an enumeration this ceiling admits keeps them.
    capexact = c("max_matdim")
    capwarn = 1000
    if (exact) {
        if (M >= . | M > capexact) {
            st_local("wdp_err", "Error: riexact requires enumerating every assignment, but there are " + strtrim(nps) + " (ceiling: " + strofreal(capexact) + "). Use reps().")
            return
        }
        if (M > capwarn) st_local("wdp_caut1", "riexact is enumerating " + strtrim(nps) + " assignments; this may be slow.")
        R = M
    }
    else {
        R = reps
        if (M < . & reps > 0.1*M) st_local("wdp_caut2", "reps(" + strofreal(reps) + ") exceeds 10% of the " + strtrim(nps) + " possible assignments; consider riexact.")
    }
    st_local("wdp_R", strofreal(R))
    // NOTE the possible-assignment count and the enumeration are produced by two
    // INDEPENDENT algorithms: R comes from the log-factorial formula above, the columns of
    // A from the recursive enumerator below (this J() allocation is thrown away in the
    // exact branch). Only their AGREEMENT makes the rep loop correct, and nothing
    // reconciles them. The loop is driven by wdp_R and reads the matrix with el(), which
    // returns MISSING out of range rather than erroring (measured, Stata 19), and a missing
    // onset is wooldid's never-treated code - so R > cols(A) yields replications in which
    // every cluster is silently a control, and R < cols(A) yields a non-exhaustive
    // enumeration whose completeness flag still claims exact shares. The two routines agree
    // because both bucket every missing onset as ONE never-treated level (the
    // `:| (v :>= . :& levels[k] :>= .)' clause in the counter, the same test in
    // wooldid_rix_msp): exact for `.', wrong for extended missings (.a, .b), which
    // uniqrows() keeps as distinct levels
    A = J(C, R, .)
    if (exact) {
        // enumerate per-stratum multiset permutations, then take the cartesian product
        A = wooldid_rix_enum(ons, str)
        // locate the observed assignment among the enumerated columns. It is always one of
        // them (the enumeration is every distinct multiset permutation), but not necessarily
        // the first: each stratum is enumerated from its sorted onset vector, so the identity
        // column sits wherever the observed order falls. Missing onsets (never-treated) are one
        // level here, exactly as in wooldid_rix_msp's own multiset test.
        for (oc = 1; oc <= cols(A); oc++) {
            if (all((A[., oc] :== ons) :| (A[., oc] :>= . :& ons :>= .))) {
                st_local("wdp_obsrow", strofreal(oc))
                oc = cols(A)
            }
        }
    }
    else {
        // each draw shuffles the onsets within each stratum, strata in ascending order; the
        // strata's row sets are found once, before the draws
        us = uniqrows(str)
        ns = rows(us)
        ix = J(ns, 1, NULL)
        for (si = 1; si <= ns; si++) ix[si] = &selectindex(str :== us[si])
        for (r = 1; r <= R; r++) {
            v = ons
            for (si = 1; si <= ns; si++) v[*ix[si]] = jumble(ons[*ix[si]])
            A[., r] = v
        }
    }
    st_matrix(assignname, A)
}

real matrix wooldid_rix_enum(real colvector ons, real colvector str)
{
    real matrix A, B, S1
    real colvector idx
    real scalar si, n1, n2, a, b
    // per-stratum enumerations, combined by cartesian product
    A = J(rows(ons), 0, .)
    for (si = 1; si <= rows(uniqrows(str)); si++) {
        idx = selectindex(str :== uniqrows(str)[si])
        S1 = wooldid_rix_msp(sort(ons[idx], 1))
        if (cols(A) == 0) {
            A = J(rows(ons), cols(S1), .)
            for (b = 1; b <= cols(S1); b++) A[idx, b] = S1[., b]
        }
        else {
            n1 = cols(A)
            n2 = cols(S1)
            B = J(rows(ons), n1*n2, .)
            for (a = 1; a <= n1; a++) {
                for (b = 1; b <= n2; b++) {
                    B[., (a-1)*n2 + b] = A[., a]
                    B[idx, (a-1)*n2 + b] = S1[., b]
                }
            }
            A = B
        }
    }
    return(A)
}

real matrix wooldid_rix_msp(real colvector v)
{
    real matrix R, S
    real colvector rest, lv
    real scalar k, j
    // all distinct permutations of multiset v (v sorted), columns = permutations
    if (rows(v) == 1) return(v)
    lv = uniqrows(v)
    R = J(rows(v), 0, .)
    for (k = 1; k <= rows(lv); k++) {
        j = selectindex(v :== lv[k] :| (v :>= . :& lv[k] :>= .))[1]
        if (j == rows(v)) rest = v[|1 \ j-1|]
        else if (j == 1) rest = v[|2 \ .|]
        else rest = v[|1 \ j-1|] \ v[|j+1 \ .|]
        S = wooldid_rix_msp(rest)
        R = R, (J(1, cols(S), lv[k]) \ S)
    }
    return(R)
}
end


*** probabilities-method draws (design distribution): per-cluster categorical
*** draws from user-specified probabilities; count = product of support sizes
cap mata: mata drop wooldid_rixp()
mata:
void wooldid_rixp(real colvector ons, real matrix P, real rowvector lvl,
                    real scalar reps, string scalar assignname)
{
    real matrix A
    real colvector cum
    real scalar C, K, c, r, k, u, lnS, zp, obsk
    string scalar nps
    C = rows(ons)
    K = cols(lvl)
    lnS = 0
    zp = 0
    for (c = 1; c <= C; c++) {
        lnS = lnS + ln(sum(P[c, .] :> 0))
        obsk = 0
        for (k = 1; k <= K; k++) {
            if (ons[c] == lvl[k]) obsk = k
        }
        if (obsk == 0 | (obsk > 0 ? P[c, obsk] <= 0 : 0)) zp = 1
    }
    if (lnS < 34) nps = strofreal(round(exp(lnS)), "%20.0f")
    else nps = strofreal(exp(lnS - floor(lnS/ln(10))*ln(10)), "%9.4f") + "e+" + strofreal(floor(lnS/ln(10)), "%3.0f")
    st_local("wdp_npd", strofreal((lnS < 700 ? round(exp(lnS)) : .), "%20.0f"))
    st_local("wdp_nps", strtrim(nps))
    st_local("wdp_R", strofreal(reps))
    if (exp(lnS) < . & reps > 0.1*exp(lnS)) st_local("wdp_caut2", "reps(" + strofreal(reps) + ") exceeds 10% of the " + strtrim(nps) + " possible assignments in the design's support.")
    if (zp) st_local("wdp_caut0", "the observed assignment has zero probability under the specified design.")
    A = J(C, reps, .)
    for (r = 1; r <= reps; r++) {
        for (c = 1; c <= C; c++) {
            // this loop can leave A[c, r] MISSING if u exceeds the last cumulative bin,
            // and a missing onset means never-treated downstream - so the cluster silently
            // becomes a control in that replication, rc 0, no message. It cannot happen
            // because wooldid_rip rescales every row so its cumulative sum ends at 1 to
            // within about K*eps, which the 1e-12 cushion below covers; a P matrix arriving
            // by any other route must be normalized first. `k = K + 1' is the deliberate
            // loop break, written as a counter assignment
            cum = runningsum(P[c, .])'
            u = runiform(1, 1)
            for (k = 1; k <= K; k++) {
                if (u <= cum[k] + 1e-12) {
                    A[c, r] = lvl[k]
                    k = K + 1
                }
            }
        }
    }
    st_matrix(assignname, A)
}
end

*** several untreated cohorts (wooldid_rirun): the cohort code, a second cluster-level
*** assignment beside the onset. Frame <fr> holds one row per cluster, in the row order of the
*** assignment matrices, with its cohort code (cohv) and design onset (onsv). prob = 0:
*** <cohname> holds the drawn codes (wooldid_rix run on the codes) and <assignname> is filled
*** with each drawn code's design onset, missing for an untreated cohort. prob = 1:
*** <assignname> holds the onsets drawn from riprobs() (wooldid_rixp) and <cohname> is filled
*** with the code of each drawn onset's cohort; a cluster that drew no onset is placed in an
*** untreated cohort with probability proportional to that cohort's observed number of
*** clusters, by one uniform draw per such cluster. Those draws come after the onset draws of
*** every replication (replication by replication, clusters in frame order), so the onset
*** draws are the numbers they would be with the untreated cohorts merged into one
cap mata: mata drop wooldid_rixc()
mata:
void wooldid_rixc(string scalar fr, string scalar cohv, string scalar onsv,
                  string scalar assignname, string scalar cohname, real scalar prob)
{
    real matrix M, A, K
    real colvector coh, ons, a, k, ix, uc, cum
    real scalar C, j, r, c, u
    string scalar curfr
    curfr = st_framecurrent()
    st_framecurrent(fr)
    coh = st_data(., cohv)
    ons = st_data(., onsv)
    st_framecurrent(curfr)
    C = rows(coh)
    // one row per cohort: its code and its design onset, which is constant within the cohort
    // (wooldid_rictl's checks) and missing for an untreated cohort
    M = uniqrows((coh, ons))
    if (!prob) {
        a = vec(st_matrix(cohname))
        k = J(rows(a), 1, .)
        for (j = 1; j <= rows(M); j++) {
            ix = selectindex(a :== M[j, 1])
            if (rows(ix)) k[ix] = J(rows(ix), 1, M[j, 2])
        }
        st_matrix(assignname, colshape(k, C)')
        return
    }
    A = st_matrix(assignname)
    a = vec(A)
    k = J(rows(a), 1, .)
    for (j = 1; j <= rows(M); j++) {
        if (M[j, 2] >= .) continue
        ix = selectindex(a :== M[j, 2])
        if (rows(ix)) k[ix] = J(rows(ix), 1, M[j, 1])
    }
    K = colshape(k, C)'
    // the untreated cohorts, in ascending code order, and the cumulative shares of their
    // observed clusters; the last share is 1 by the loop's bound, whatever the rounding
    uc = select(M[., 1], M[., 2] :>= .)
    cum = J(rows(uc), 1, .)
    for (j = 1; j <= rows(uc); j++) cum[j] = sum((coh :== uc[j]) :& (ons :>= .))
    cum = runningsum(cum) / sum(cum)
    for (r = 1; r <= cols(A); r++) {
        for (c = 1; c <= C; c++) {
            if (A[c, r] < .) continue
            u = runiform(1, 1)
            j = 1
            while (j < rows(uc) & u > cum[j]) j++
            K[c, r] = uc[j]
        }
    }
    st_matrix(cohname, K)
}
end

*** the shared riprobs() parser: validates the grammar against the data's onset
*** levels and cluster values; in engine mode (pname != "") also emits the probability
*** matrix with rows in ascending cluster order and the level vector in user order.
*** on any violation, sets the local riperr (caller raises r(198))
cap mata: mata drop wooldid_rip()
mata:
void wooldid_rip(string scalar spec, string scalar onsname, string scalar lvlstr,
                   string scalar clusstr, string scalar pname, string scalar lname)
{
    string vector grp, groups
    string scalar cur
    string rowvector tok, dlv, dcl
    real rowvector lvl, seen, dl, dc
    real matrix P
    real colvector cval, ord
    real scalar G, g, K, C, c, k, j, ssum, v, ing, hit
    st_local("riperr", "")
    grp = tokens(subinstr(subinstr(spec, "(", " __GRP__ ", .), ")", " __END__ ", .))
    // regroup
    groups = J(0, 1, "")
    cur = ""
    ing = 0
    for (g = 1; g <= cols(grp); g++) {
        if (grp[g] == "__GRP__") {
            if (ing) {
                st_local("riperr", "Error: riprobs() has a '(' inside a group; check the parentheses.")
                return
            }
            ing = 1
            cur = ""
        }
        else if (grp[g] == "__END__") {
            if (!ing) {
                st_local("riperr", "Error: riprobs() has an unmatched ')'.")
                return
            }
            ing = 0
            groups = groups \ cur
        }
        else if (ing) cur = cur + " " + grp[g]
        else {
            st_local("riperr", "Error: riprobs() has text outside parenthesized groups: " + grp[g])
            return
        }
    }
    if (ing) {
        st_local("riperr", "Error: riprobs() has an unmatched '('.")
        return
    }
    G = rows(groups)
    if (G < 2) {
        st_local("riperr", "Error: riprobs() needs the onset-level group plus one group per cluster.")
        return
    }
    // group 1: onset varname + level order
    tok = tokens(groups[1])
    if (cols(tok) < 3) {
        st_local("riperr", "Error: riprobs() first group must be (onsetvar level level ...).")
        return
    }
    if (tok[1] != onsname) {
        st_local("riperr", "Error: riprobs() first group names '" + tok[1] + "' but the timing variable is '" + onsname + "'.")
        return
    }
    K = cols(tok) - 1
    lvl = J(1, K, .)
    for (k = 1; k <= K; k++) {
        // strict token rule: only the literal "." names the never-treated level, and any
        // other token must parse to a nonmissing number. otherwise a garbage token
        // strtoreal's to missing and silently aliases the never-treated level, and a
        // duplicate listed level passes a one-way membership check - either way a realized
        // onset level vanishes from the randomization design with rc 0
        if (tok[k+1] == ".") lvl[k] = .
        else {
            lvl[k] = strtoreal(tok[k+1])
            if (lvl[k] >= .) {
                st_local("riperr", "Error: riprobs() onset level token '" + tok[k+1] + "' is not a number or the never-treated marker '.'.")
                return
            }
        }
        // duplicate rejection (mata missing == missing is true, so this also catches a
        // second '.'); together with the count and exactly-once membership checks below
        // this makes listed-vs-realized levels a bijection
        for (j = 1; j < k; j++) {
            if (lvl[j] == lvl[k]) {
                st_local("riperr", "Error: riprobs() lists onset level '" + tok[k+1] + "' more than once.")
                return
            }
        }
    }
    // level set must equal the data's level set
    dlv = tokens(lvlstr)
    if (cols(dlv) != K) {
        st_local("riperr", "Error: riprobs() lists " + strofreal(K) + " onset levels but the data (within sample) has " + strofreal(cols(dlv)) + ".")
        return
    }
    dl = strtoreal(dlv)
    for (k = 1; k <= K; k++) {
        if (sum(dl :== lvl[k]) != 1) {
            st_local("riperr", "Error: riprobs() onset level '" + tok[k+1] + "' does not match the data's onset levels (" + lvlstr + ").")
            return
        }
    }
    // cluster groups
    C = G - 1
    dcl = tokens(clusstr)
    if (cols(dcl) != C) {
        st_local("riperr", "Error: riprobs() has " + strofreal(C) + " cluster group(s) but the data (within sample) has " + strofreal(cols(dcl)) + " cluster value(s).")
        return
    }
    cval = J(C, 1, .)
    P = J(C, K, .)
    for (g = 2; g <= G; g++) {
        tok = tokens(groups[g])
        if (cols(tok) != K + 1) {
            st_local("riperr", "Error: riprobs() cluster group (" + groups[g] + " ) must have the cluster value plus exactly " + strofreal(K) + " probabilities.")
            return
        }
        cval[g-1] = strtoreal(tok[1])
        ssum = 0
        for (k = 1; k <= K; k++) {
            v = strtoreal(tok[k+1])
            if (v >= . | v < 0) {
                st_local("riperr", "Error: riprobs() has an invalid probability in group (" + groups[g] + " ).")
                return
            }
            P[g-1, k] = v
            ssum = ssum + v
        }
        if (abs(ssum - 1) > 1e-6) {
            st_local("riperr", "Error: riprobs() probabilities for cluster value " + tok[1] + " sum to " + strofreal(ssum) + ", not 1.")
            return
        }
        // normalize the row so its cumulative sum ends exactly at 1 (within ~K*eps, absorbed by the
        // draw loop's +1e-12 cushion). a row accepted a hair under 1 by the tolerance above would
        // otherwise leave a deficit tail where a uniform draw matches no probability column, leaving
        // the assignment cell missing - which downstream is wooldid's never-treated code, silently.
        // division by a positive ssum preserves zero/positive sign patterns, so the observed-support
        // check and support counts are unaffected; exact-sum rows are bitwise unchanged (ssum==1)
        if (ssum != 1) P[g-1, .] = P[g-1, .] :/ ssum
    }
    // cluster set must equal the data's, no duplicates
    dc = strtoreal(dcl)
    seen = J(1, C, 0)
    for (c = 1; c <= C; c++) {
        hit = 0
        for (k = 1; k <= C; k++) {
            if (dc[k] == cval[c]) {
                if (seen[k]) {
                    st_local("riperr", "Error: riprobs() lists cluster value " + strofreal(cval[c]) + " more than once.")
                    return
                }
                seen[k] = 1
                hit = 1
            }
        }
        if (!hit) {
            st_local("riperr", "Error: riprobs() cluster value " + strofreal(cval[c]) + " is not a value of the cluster variable (within sample).")
            return
        }
    }
    if (pname != "") {
        // rows in ascending cluster order = the engine's map-frame order.
        // That equality is not self-evident and is enforced 7,000 lines away: wooldid_rirun
        // sorts the map frame by (ristrata, clus), and wooldid_rictl refuses ristrata()
        // with randinf(probabilities) - so under probabilities the stratum key is constant and
        // the frame order collapses to ascending cluster. wooldid_rixp then pairs P's row c
        // with ons's row c positionally, with no key.
        // If stratified probability designs are ever allowed (the caution text beside that
        // refusal actively recommends ristrata() for the shuffle case), every cluster
        // silently receives another cluster's probability row wherever cluster order crosses
        // stratum order - a wrong randomization design with rc 0. Key P to the frame by cluster
        // value at that point, the way __wdprow keys the assignment matrix
        ord = order(cval, 1)
        st_matrix(pname, P[ord, .])
        st_matrix(lname, lvl)
    }
}
end


cap mata: mata drop wooldid_bootcellkey()
cap mata: mata drop wooldid_bootcellkeys()
cap mata: mata drop wooldid_bootcellkeym()
cap mata: mata drop wooldid_bootcells()
cap mata: mata drop wooldid_bootsavemk()
cap mata: mata drop wooldid_bootwnames()
cap mata: mata drop wooldid_bootwrow()
cap mata: mata drop wooldid_bootwrowx()
cap mata: mata drop wooldid_bootcellwire()

cap mata: mata drop wooldid_ct2count()
mata:
// called by the lattice within-piece refusal (wooldid_ccscreen) for its effect on
// c(sortrngstate) only; the result is discarded. It counts the flagged lattice pieces whose
// treated cell still carries a live dose-slope term. cv holds I*1000000 + T on one row per
// flagged piece (a piece with rows, one dose value, nonzero) and is missing elsewhere. A term
// is a treated cell's dose term when its name has the _i, _t and 1.targetflag factors and a
// c.<contreat> factor; it is live when nothing in the name carries an omission flag.
// Components are matched by the whole variable name after the dot, so one tempvar name can
// never match inside another. Stage one reads the stripe of e(b), so no macro holds the
// column list.
real scalar wooldid_ct2count(string scalar I, string scalar T, string scalar F,
                             string scalar CT, string scalar cv)
{
    string matrix cs
    string rowvector pc
    string scalar tok, p, nm
    real scalar n, k, j, d, ii, tt, hasf, hasd, m, cnt
    real colvector live, fl
    cs = st_matrixcolstripe("e(b)")
    n = rows(cs)
    live = J(n, 1, .)
    m = 0
    for (k = 1; k <= n; k++) {
        tok = cs[k, 2]
        if (strpos(tok, "o.") > 0) continue
        pc = tokens(subinstr(tok, "#", " "))
        ii = .
        tt = .
        hasf = 0
        hasd = 0
        for (j = 1; j <= cols(pc); j++) {
            p = pc[j]
            d = strpos(p, ".")
            if (d == 0) continue
            nm = substr(p, d + 1, .)
            if (nm == I) ii = strtoreal(ustrregexra(substr(p, 1, d - 1), "[^0-9]", ""))
            if (nm == T) tt = strtoreal(ustrregexra(substr(p, 1, d - 1), "[^0-9]", ""))
            if (nm == F & ustrregexra(substr(p, 1, d - 1), "[^0-9]", "") == "1") hasf = 1
            if (p == "c." + CT) hasd = 1
        }
        if (ii >= . | tt >= . | hasf == 0 | hasd == 0) continue
        m++
        live[m] = ii*1000000 + tt
    }
    fl = st_data(., cv)
    fl = select(fl, fl :< .)
    if (rows(fl) == 0 | m == 0) return(0)
    live = uniqrows(live[1..m])
    cnt = 0
    for (k = 1; k <= rows(fl); k++) {
        if (anyof(live, fl[k])) cnt++
    }
    return(cnt)
}
end

cap mata: mata drop wooldid_cpord()
mata:
// the polynomial order of the dose in the fitted model, for the lattice piece rules of
// wooldid_ccscreen: the largest number of c.<dose> factors (omitted or not) in one term of
// e(b), at least 1. Read off the stripe of e(b), so no macro holds the column list
real scalar wooldid_cpord(string scalar CT)
{
    string colvector cs
    string rowvector pc
    real scalar k, m
    cs = st_matrixcolstripe("e(b)")[., 2]
    m = 1
    for (k = 1; k <= rows(cs); k++) {
        pc = tokens(subinstr(cs[k], "#", " "))
        m = max((m, sum((pc :== "c." + CT) :| (pc :== "co." + CT))))
    }
    return(m)
}
end


* bootstrap mata kernels. drop guards: the file must stay session-reloadable
cap mata: mata drop wooldid_bootdw()
cap mata: mata drop wooldid_bootgrab()
cap mata: mata drop wooldid_bootqmask()
cap mata: mata drop wooldid_bootfin()
cap mata: mata drop wooldid_bootves()
cap mata: mata drop wooldid_bootdist()
cap mata: mata drop wooldid_bootqf()
cap mata: mata drop wooldid_bootpw()
cap mata: mata drop wooldid_bootpp()
cap mata: mata drop wooldid_bootci()
cap mata: mata drop wooldid_bootbca()
cap mata: mata drop wooldid_bootppa()
cap mata: mata drop wooldid_bootqs()
cap mata: mata drop wooldid_bootz0()
cap mata: mata drop wooldid_bootveskey()
cap mata: mata drop wooldid_riq()
cap mata: mata drop wooldid_rik()
cap mata: mata drop wooldid_ritouch()
cap mata: mata drop wooldid_rimemb()
cap mata: mata drop wooldid_ritail()
cap mata: mata drop wooldid_bootptails()
cap mata: mata drop wooldid_ristat()
cap mata: mata drop wooldid_ripw()
cap mata: mata drop wooldid_riqf()
cap mata: mata drop wooldid_ricellwire()
cap mata: mata drop wooldid_risaveasg()
cap mata: mata drop wooldid_ricse()
cap mata: mata drop wooldid_rirowq()
cap mata: mata drop wooldid_riirb()
cap mata: mata drop wooldid_vspl()
cap mata: mata drop wooldid_esrelx()
cap mata: mata drop wooldid_esbanda()
cap mata: mata drop wooldid_bootband()
cap mata: mata drop wooldid_tietol()
cap mata: mata drop wooldid_sg1live()
mata:
// THE TIE RULE, defined here once and used at every site that ranks a draw against the value
// it is compared with: a draw d ties with that value s when |d - s| <= wooldid_tietol(s) =
// 1e-12*|s| (relative to s alone; s = 0 admits exact ties only). A draw that equals s in
// exact arithmetic but reaches it along a different path (a rerandomization drawing the observed
// assignment ranked against the analytic comparator, the complement of the observed
// assignment where that is itself an assignment, a bootstrap draw that takes every cluster
// once) lands off s on a side set by rounding: by a few ulps, or, for a statistic that is small
// against the coefficients it is formed from, by hundreds of ulps or more. Within the tolerance
// the rule counts it as the equal draw it is; one that lands further off (a small iteffects
// cell can) is ranked where it lands. Elementwise on a matrix
real matrix wooldid_tietol(real matrix s)
{
  return(1e-12*abs(s))
}

// draw matrix: per-rep (outer) per-cluster-ascending (inner) Gamma(1,1) draws -
// the exact rwgen bayes stream-consumption order; row multiplier = g/colsum.
// writes a C x R matrix (transposed for el() reads)
void wooldid_bootdw(string scalar fr, real scalar R, string scalar outname)
{
  string scalar cur
  real matrix N, E, P
  real scalar C, r, k
  cur = st_framecurrent()
  st_framecurrent(fr)
  N = st_data(., "__wdbn")
  st_framecurrent(cur)
  C = rows(N)
  E = J(C, R, .)
  for (r = 1; r <= R; r++) {
    for (k = 1; k <= C; k++) {
      E[k, r] = rgamma(1, 1, 1, 1)
    }
  }
  P = E :/ colsum(E)
  // every row of cluster c carries p_c itself, so the cluster's total replicate mass is
  // W_c * p_c: Rubin's Bayesian bootstrap with clusters as the exchangeable units, whose
  // replications stay centred on the observation-weighted estimand
  st_matrix(outname, P)
}

// the required set of the bootstrap's replicate rule, read off the OBSERVED fit before the
// replication loop (the shell calls it while the observed e() is live). q (1 x K, striped as
// e(b)): 0 = not required (the observed estimate is missing, so the column is excluded from
// inference and may fail freely in a replication), 1 = the coefficient is required. The walk
// is wooldid_bootwire's positional walk - the main table's rows, then each e(wdid_sglist)
// table's - which is the column order of e(b), so q == 0 is exactly bootwire's excl == 1
void wooldid_bootqmask(string scalar qname)
{
  real matrix M
  real rowvector q
  string rowvector sgl
  real scalar K, k, r, s
  K = cols(st_matrix("e(b)"))
  q = J(1, K, 0)
  M = st_matrix("e(wdidmainresults)")
  k = 0
  for (r = 1; r <= rows(M); r++) {
    k++
    if (k <= K) q[k] = (M[r, 1] < .)
  }
  sgl = tokens(st_global("e(wdid_sglist)"))
  for (s = 1; s <= cols(sgl); s++) {
    M = st_matrix("e(wdidsgresults_" + sgl[s] + ")")
    for (r = 1; r <= rows(M); r++) {
      k++
      if (k <= K) q[k] = (M[r, 1] < .)
    }
  }
  st_matrix(qname, q)
  if (K > 0) st_matrixcolstripe(qname, st_matrixcolstripe("e(b)"))
}

// name-aligned grab of the current rep e(b) into row r of the accumulation matrix;
// ame-family structural zeros (rep value exactly 0 where the observed b is nonzero)
// are blanked and counted
void wooldid_bootgrab(string scalar accname, real scalar r, string scalar obsbname,
                      | string scalar seaccname, string scalar qname)
{
  real matrix A, rb, ob, S, rV, q
  string matrix an, rn
  real scalar k, j, nb, dose, dose0, v, fail
  transmorphic t
  A = st_matrix(accname)
  an = st_matrixcolstripe(accname)
  rb = st_matrix("e(b)")
  rn = st_matrixcolstripe("e(b)")
  ob = st_matrix(obsbname)
  // when a standard-error accumulator is named (the randomization-inference engine under ritstat): this
  // rep's own standard errors, off the diagonal of its e(V), aligned by
  // the same colstripe lookup. absent (fastnose reps) or non-positive entries stay
  // missing
  dose = (args() >= 4 && seaccname != "")
  dose0 = dose
  if (dose) {
    // ORDERING CONSTRAINT: this read must stay AHEAD of the conformability test below that
    // clears `dose'. The writeback near the end of this function is guarded on `dose0' (the
    // accumulator was named), NOT on `dose', so it pushes S back unconditionally - and it is
    // only safe because S was already populated by the time dose flipped. Restructure this
    // the natural way (test conformability first, skip the read when the rep's e(V) does
    // not conform) and S stays Mata's default 0 x 0 matrix. The writeback is
    // st_replacematrix(), which refuses a matrix of the wrong shape, so that mistake
    // stops the run with a conformability error; st_matrix() there would silently replace
    // the accumulator and wipe every replication's standard errors gathered so far. A
    // replication e(V) that does not conform leaves S[r, .] missing
    S = st_matrix(seaccname)
    rV = st_matrix("e(V)")
    if (rows(rV) != rows(rn)) dose = 0
  }
  t = asarray_create()
  for (j = 1; j <= rows(rn); j++) asarray(t, rn[j,1] + ":" + rn[j,2], j)
  nb = 0
  for (k = 1; k <= rows(an); k++) {
    if (asarray_contains(t, an[k,1] + ":" + an[k,2])) {
      j = asarray(t, an[k,1] + ":" + an[k,2])
      A[r, k] = rb[1, j]
      // in ame-family columns a replication can come back at exact 0.0 not because the
      // effect is zero but because the resample lost dose variation and fastnose skips the
      // amescreen that would have caught it. So the rep is treated as not having estimated
      // that column rather than as a draw at zero, and under the bootstrap's replicate rule
      // a replication that did not estimate a required column fails whole. Two things to
      // know: the family test is an unanchored substring search on the coefficient name, so
      // any future coefficient whose name merely contains "ame" inherits the rule; and a
      // genuinely-zero ame draw is indistinguishable from a structural one, so it fails its
      // replication too and the retained distribution is conditional on being away from zero
      // - narrowing that column's interval and shrinking its percentile p. wdb_gblank counts
      // the blanks
      if (strpos(an[k,2], "ame") & rb[1, j] == 0 & ob[1, k] != 0 & ob[1, k] < .) {
        A[r, k] = .
        nb++
      }
      if (dose & A[r, k] < .) {
        v = rV[j, j]
        if (v > 0 & v < .) S[r, k] = sqrt(v)
      }
    }
  }
  // the bootstrap's replicate rule, when the caller passes the required set (wooldid_bootqmask,
  // read off the observed fit): q[k] >= 1 requires coefficient k. A replication that misses
  // a required coefficient fails whole: its row is blanked here and the
  // caller counts it failed. Without the argument (the jackknife, wooldid_rirun)
  // nothing is judged and nothing below changes the row
  fail = 0
  if (args() >= 5) {
    if (qname != "") {
      q = st_matrix(qname)
      for (k = 1; k <= cols(q) & k <= cols(A) & !fail; k++) {
        if (q[k] >= 1 & A[r, k] >= .) fail = 1
      }
    }
  }
  if (fail) A[r, .] = J(1, cols(A), .)
  // every accumulator written back below is preallocated at its final R x K shape and
  // striped when it is allocated, so the row is written back with st_replacematrix(),
  // which keeps the stripes. st_matrix() would rebuild the default r1..rR row stripe on
  // every call, a cost quadratic in R paid once per replication (cubic over the run:
  // about 0.2 s a call at R = 8,000)
  st_replacematrix(accname, A)
  if (dose0) st_replacematrix(seaccname, S)
  st_local("wdb_gblank", strofreal(nb))
  if (args() >= 5) st_local("wdb_qfail", strofreal(fail))
}

// finalize: per-column mean/se over available reps (R-1, deviations from the rep
// mean); LISTWISE complete-case covariance over non-excluded columns;
// sentinel -1e100 diagonals + zero off-diagonals for excluded/<2-available columns.
// THE TWO MOMENT PASSES: se[k] is computed over rows where column k is available, the
// covariance over rows complete across every non-excluded column (that count is reported as
// e(boot_N_V)). Under the replicate rule a completed replication carries every non-excluded
// column, so the two row sets coincide on every non-excluded column; they differ only on
// excluded columns, which are sentinel-blanked anyway. The listwise diagonal is rescaled to
// se below, so sqrt(diag(e(V_boot))) is the printed se on every identified column.
void wooldid_bootfin(string scalar accname, string scalar exclname, string scalar sename, string scalar meanname, string scalar vname, string scalar cntname)
{
  real matrix A, V, CC, dev
  real rowvector excl, se, mn, cnt
  real colvector use
  real colvector ok
  real scalar K, k, j, nlw
  A = st_matrix(accname)
  excl = st_matrix(exclname)
  K = cols(A)
  se = J(1, K, .)
  mn = J(1, K, .)
  cnt = J(1, K, 0)
  for (k = 1; k <= K; k++) {
    use = selectindex(A[., k] :< .)
    cnt[k] = length(use)
    if (excl[k] == 0 & cnt[k] >= 2) {
      mn[k] = mean(A[use, k])
      se[k] = sqrt(variance(A[use, k]))
    }
  }
  // listwise complete-case rows over non-excluded columns
  V = J(K, K, 0)
  nlw = 0
  real rowvector keep
  keep = selectindex(excl :== 0)
  if (length(keep) > 0) {
    CC = A[., keep']
    ok = rowmissing(CC) :== 0
    if (sum(ok) >= 2) {
      CC = select(CC, ok)
      nlw = rows(CC)
      dev = CC :- mean(CC)
      V[keep, keep] = (dev' * dev) / (nlw - 1)
    }
  }
  // make the diagonal of the listwise covariance be the per-column bootstrap standard error the
  // table actually prints. The two passes run on the same rows on every non-excluded column,
  // so the rescale is the identity up to rounding; it is what keeps sqrt(diag(V)) bit-equal to
  // the se column, so a hand test or lincom reproduces the bootcitype(wald) numbers the help
  // promises.
  // Rescaling by a positive diagonal is a congruence transform, so every listwise correlation
  // is preserved exactly and positive semi-definiteness with it. Only the identified diagonals
  // are touched: a column with no listwise variance keeps V[k,k] == 0 and falls into the
  // sentinel branch below, and se, mn, cnt, nlw and the exclusion list are untouched. Written
  // in the broadcast form rather than as V :* (vsc' * vsc) to avoid allocating a second K x K
  // temporary; the two are arithmetically identical. Overflow is not a concern: Cauchy-Schwarz
  // bounds every rescaled off-diagonal by se_k * se_j.
  real rowvector vsc
  if (nlw >= 2) {
    vsc = J(1, K, 1)
    for (k = 1; k <= K; k++) {
      if (excl[k] == 0 & V[k,k] > 0 & se[k] < . & se[k] > 0) vsc[k] = se[k]/sqrt(V[k,k])
    }
    V = (V :* vsc') :* vsc
  }
  for (k = 1; k <= K; k++) {
    // -1e100 IS THE PACKAGE'S "this variance does not exist; display missing" SENTINEL -
    // the same one the partial-identification rescue writes - and not a number to be read.
    // It survives the trip into e(V) because `ereturn repost V=' does not re-run the
    // positive-definiteness screen that `ereturn post' applies (measured; see the notes at
    // the repost site and in wooldid_vspl). So the matrix leaving this function is
    // deliberately NON-PSD, and a user's hand test or lincom touching a sentinel column
    // builds a quadratic form on a -1e100 variance with no error raised. NOTE the branch
    // also fires on V[k,k] == 0, i.e. when the LISTWISE pass found no variance for column
    // k - the per-column se[k] above may still be finite and displayed, so a column can
    // show a standard error in the table and carry the sentinel in e(V)
    if (excl[k] == 1 | cnt[k] < 2 | V[k,k] == 0) {
      V[k, .] = J(1, K, 0)
      V[., k] = J(K, 1, 0)
      V[k, k] = -1e100
    }
  }
  st_matrix(sename, se)
  st_matrix(meanname, mn)
  st_matrix(vname, V)
  st_matrix(cntname, cnt)
  st_local("wdb_nlw", strofreal(nlw))
}

// V_es subblock: listwise covariance of the acc columns matching the analytic
// V_es matrix's row names (relyr-anchored); succeeds only if every name maps and
// >= 2 listwise rows exist. Only oldname's stripes are read, so for a withheld family
// the caller passes a zero template striped with the e(b_es_*) horizon names
void wooldid_bootves(string scalar accname, string scalar exclname, string scalar fk, string scalar oldname, string scalar newname)
{
  real matrix A, CC, dev, V
  real rowvector idx, excl
  real colvector ok
  string matrix an, vn
  string scalar key, nm
  real scalar m, k, j, found
  transmorphic t
  A = st_matrix(accname)
  an = st_matrixcolstripe(accname)
  excl = st_matrix(exclname)
  vn = st_matrixrowstripe(oldname)
  m = rows(vn)
  t = asarray_create()
  for (j = 1; j <= rows(an); j++) asarray(t, an[j,2], j)
  idx = J(1, m, .)
  // V_es row names are pre#/post# labels; the e(b) name is ES_<fk-ish>_<label>.
  // map by suffix match on the estimand family embedded in fk
  for (k = 1; k <= m; k++) {
    nm = vn[k,2]
    // candidate e(b) names for this family
    key = wooldid_bootveskey(fk, nm)
    if (asarray_contains(t, key)) idx[k] = asarray(t, key)
  }
  if (missing(idx)) {
    st_local("wdb_vesok", "0")
    return
  }
  for (k = 1; k <= m; k++) {
    if (excl[idx[k]] == 1) {
      st_local("wdb_vesok", "0")
      return
    }
  }
  CC = A[., idx']
  ok = rowmissing(CC) :== 0
  if (sum(ok) < 2) {
    st_local("wdb_vesok", "0")
    return
  }
  CC = select(CC, ok)
  dev = CC :- mean(CC)
  V = (dev' * dev) / (rows(CC) - 1)
  st_matrix(newname, V)
  st_matrixrowstripe(newname, vn)
  st_matrixcolstripe(newname, st_matrixcolstripe(oldname))
  st_local("wdb_vesok", "1")
}

// e(b) column name for V_es family fk + relyr label nm:
// fk in {att, att_it, ame, ame_it} [+ _s<sg>]: ES_<base>_<label> or
// ES_<base>_SG<sg>_<label> with base = att/att_it/ame/ame_it
string scalar wooldid_bootveskey(string scalar fk, string scalar nm)
{
  if (regexm(fk, "^(att_it|att|ame_it|ame)_s([0-9]+)$")) {
    return("ES_" + regexs(1) + "_SG" + regexs(2) + "_" + nm)
  }
  return("ES_" + fk + "_" + nm)
}

// dense bootdist (completed rows only)
void wooldid_bootdist(string scalar accname, string scalar outname, | string scalar seaccname, string scalar seoutname)
{
  // rows are kept iff the COEFFICIENT row has any non-missing entry, and the same mask is
  // applied to the standard-error accumulator when one is given - so the coefficient draws and
  // the standard-error draws stay row-aligned and a user pairing them row by row studentizes the
  // same replication. compacting each on its own mask would keep a replication with
  // coefficients but no usable VCE in one and drop it from the other
  real matrix A, S
  real colvector ok
  A = st_matrix(accname)
  ok = rowsum(A :< .) :> 0
  st_matrix(outname, select(A, ok))
  if (args() >= 4 && seaccname != "") {
    S = st_matrix(seaccname)
    st_matrix(seoutname, select(S, ok))
  }
}

// ---- bootstrapped CELL surfaces: e(iteffects) and e(cfx*) ----
// key for a iteffects row: "i|onset|relyr" from its first, second and fourth columns; key
// for a cfx row: its row name (the lattice level). An R x ncells accumulator carries the
// cell estimate (or, in the *se twin, the cell's analytic se) per replication, matched by
// key so a replication that lacks a cell leaves it missing rather than shifting the rest
string colvector wooldid_bootcellkeym(real matrix M)
{
  string colvector k
  real scalar i
  k = J(rows(M), 1, "")
  for (i = 1; i <= rows(M); i++) k[i] = strtoname("k" + strofreal(M[i,1], "%16.0g") + "_" + strofreal(M[i,2], "%16.0g") + "_" + strofreal(M[i,4], "%16.0g"))
  return(k)
}
string colvector wooldid_bootcellkey(string scalar mname, real scalar isgt)
{
  real matrix M
  string colvector k
  string matrix rs
  real scalar i
  M = st_matrix(mname)
  if (isgt) k = wooldid_bootcellkeym(M)
  else {
    rs = st_matrixrowstripe(mname)
    k = J(rows(rs), 1, "")
    for (i = 1; i <= rows(rs); i++) k[i] = strtoname("r" + rs[i, 1] + "_" + rs[i, 2])
  }
  return(k)
}
void wooldid_bootcellkeys(string scalar mname, string scalar accname, real scalar reps, real scalar isgt)
{
  string colvector k
  real matrix A
  k = wooldid_bootcellkey(mname, isgt)
  A = J(reps, rows(k), .)
  st_matrix(accname, A)
  st_matrixcolstripe(accname, (J(rows(k), 1, ""), k))
}
// per-replication harvest: iteffects estimate (col 5); cfx b (col 1) and, with dose, se (col 2)
// mapfr/ivar (optional): under the physical re-id leg the replication ran on fresh unit
// codes (__wdbnewi = group(resampled cluster, i)), so its e(iteffects) rows are keyed on
// codes that mean nothing to the observed table - matching them by code harvests the
// wrong cells when the original codes are 1..N and nothing otherwise.
// The frame that ran the replication still holds both columns: translate each row's unit
// code back to the ORIGINAL i before keying. A twice-drawn cluster yields two copies
// with identical cell coefficients; the first copy is kept. Cells of undrawn units stay
// missing for the replication
void wooldid_bootcells(string scalar prefix, real scalar r, real scalar ncfx, real scalar dose, | string scalar mapfr, string scalar ivar)
{
  real matrix A, S, M
  string colvector ak, mk
  string matrix cs
  real scalar j, k, c, remap
  real colvector nv, ov
  transmorphic t, tm
  string scalar nm, cur
  remap = (args() >= 6 ? mapfr != "" : 0)
  // iteffects
  M = st_matrix("e(iteffects)")
  if (rows(M) > 0 & st_matrix(prefix + "_gt") != J(0,0,.)) {
    A = st_matrix(prefix + "_gt")
    cs = st_matrixcolstripe(prefix + "_gt")
    if (remap) {
      cur = st_framecurrent()
      st_framecurrent(mapfr)
      nv = st_data(., "__wdbnewi")
      ov = st_data(., ivar)
      st_framecurrent(cur)
      tm = asarray_create("real")
      for (j = 1; j <= rows(nv); j++) asarray(tm, nv[j], ov[j])
      for (j = 1; j <= rows(M); j++) {
        if (asarray_contains(tm, M[j, 1])) M[j, 1] = asarray(tm, M[j, 1])
      }
    }
    mk = wooldid_bootcellkeym(M)
    t = asarray_create()
    for (j = 1; j <= rows(mk); j++) {
      if (!asarray_contains(t, mk[j])) asarray(t, mk[j], j)
    }
    for (k = 1; k <= rows(cs); k++) {
      if (!asarray_contains(t, cs[k, 2])) continue
      j = asarray(t, cs[k, 2])
      A[r, k] = M[j, 5]
    }
    // written back in place, as in wooldid_bootgrab: the accumulators were allocated at
    // their final shape and striped by wooldid_bootcellkeys
    st_replacematrix(prefix + "_gt", A)
  }
  // cfx matrices, by the names recorded in the observed e(wdid_cfxmats) order
  for (c = 1; c <= ncfx; c++) {
    nm = st_local("wdb_cfxname" + strofreal(c))
    if (nm == "") continue
    M = st_matrix("e(" + nm + ")")
    if (rows(M) == 0) continue
    A = st_matrix(prefix + "_cfx" + strofreal(c))
    if (A == J(0,0,.)) continue
    cs = st_matrixcolstripe(prefix + "_cfx" + strofreal(c))
    mk = wooldid_bootcellkey("e(" + nm + ")", 0)
    t = asarray_create()
    for (j = 1; j <= rows(mk); j++) asarray(t, mk[j], j)
    if (dose) S = st_matrix(prefix + "_cfx" + strofreal(c) + "se")
    for (k = 1; k <= rows(cs); k++) {
      if (!asarray_contains(t, cs[k, 2])) continue
      j = asarray(t, cs[k, 2])
      A[r, k] = M[j, 1]
      if (dose & cols(M) >= 2) {
        if (M[j, 2] > 0 & M[j, 2] < .) S[r, k] = M[j, 2]
      }
    }
    st_replacematrix(prefix + "_cfx" + strofreal(c), A)
    if (dose) {
      st_replacematrix(prefix + "_cfx" + strofreal(c) + "se", S)
    }
  }
}
// bootsave(): fill the (empty) current frame from the accumulators. Row 1 is the observed
// run (_rep = 0), rows 2.. the replications by index (failed ones all missing). Variable
// names are the accumulator column names made valid with strtoname(); a name collision
// or an over-long name makes st_addvar fail, which the caller reports
void wooldid_bootsavemk(string scalar acc, string scalar obsb, string scalar seacc, string scalar aseobs,
                        | string scalar wmat, real scalar wobs)
{
  real matrix A, B, S, AS, W
  string matrix cs, wcs
  real scalar R, K, k, idx
  string scalar nm
  A = st_matrix(acc); cs = st_matrixcolstripe(acc); B = st_matrix(obsb)
  R = rows(A); K = cols(A)
  st_addobs(R + 1)
  idx = st_addvar("double", "_rep"); st_store(., idx, (0::R))
  for (k = 1; k <= K; k++) {
    nm = strtoname(cs[k, 2])
    idx = st_addvar("double", nm); st_store(., idx, B[1, k] \ A[., k])
  }
  if (seacc != "") {
    S = st_matrix(seacc); AS = st_matrix(aseobs)
    for (k = 1; k <= K; k++) {
      nm = substr("se_" + strtoname(cs[k, 2]), 1, 32)
      idx = st_addvar("double", nm); st_store(., idx, AS[1, k] \ S[., k])
    }
  }
  // the resample - w_<cluster> multiplicities (standard) or Dirichlet multipliers (bayes);
  // the observed row carries wobs (1, or 1/C under bayes where the multipliers sum to 1 per
  // replication)
  if (args() >= 5) {
    if (wmat != "") {
      W = st_matrix(wmat); wcs = st_matrixcolstripe(wmat)
      for (k = 1; k <= cols(W); k++) {
        nm = substr(strtoname(wcs[k, 2]), 1, 32)
        if (_st_varindex(nm) < .) continue
        idx = st_addvar("double", nm); st_store(., idx, wobs \ W[., k])
      }
    }
  }
}

// helpers. bootwnames: name the resample matrix's columns w_<cluster value> from the
// map frame (called inside it; rows are in map-frame order). bootwrow: row r from the map
// frame's __wdbdraw (count and bayes legs). bootwrowx: row r from an expanded resample
// frame - the multiplicity of each ORIGINAL cluster is the number of distinct resampled
// cluster ids (idcluster) it received; clusters not drawn get 0
void wooldid_bootwnames(string scalar wmat, string scalar clusv)
{
  real colvector cv
  real scalar c
  string matrix cs
  cv = st_data(., clusv)
  cs = J(rows(cv), 2, "")
  for (c = 1; c <= rows(cv); c++) cs[c, 2] = strtoname("w_" + strofreal(cv[c], "%20.0g"))
  st_matrixcolstripe(wmat, cs)
}
void wooldid_bootwrow(string scalar wmat, real scalar r, string scalar drawv)
{
  real matrix W
  W = st_matrix(wmat)
  W[r, .] = st_data(., drawv)'
  // written back in place: st_replacematrix() keeps the w_<cluster> stripes set at allocation
  // and costs nothing in R, where st_matrix() rebuilt the stripes at a cost quadratic in R
  st_replacematrix(wmat, W)
}
void wooldid_bootwrowx(string scalar wmat, real scalar r, string scalar clusv, string scalar nsv)
{
  real matrix W, D, U
  string matrix cs
  real scalar c, k
  transmorphic t
  W = st_matrix(wmat)
  cs = st_matrixcolstripe(wmat)
  t = asarray_create()
  asarray_notfound(t, 0)
  for (k = 1; k <= rows(cs); k++) asarray(t, cs[k, 2], k)
  D = uniqrows(st_data(., (clusv, nsv)))
  W[r, .] = J(1, cols(W), 0)
  for (c = 1; c <= rows(D); c++) {
    k = asarray(t, strtoname("w_" + strofreal(D[c, 1], "%20.0g")))
    if (k > 0) W[r, k] = W[r, k] + 1
  }
  st_replacematrix(wmat, W)
}

// per-cell bootstrap inference for the iteffects and cfx surfaces: percentile, bias-corrected
// or wald, with the bootstrap SD as se. mname is the results
// matrix and is MUTATED IN PLACE - obscol, secol, pcol, lbcol and ubcol are column
// POSITIONS in it, not names. isgt selects how rows are keyed: iteffects cell keys when 1,
// cfx row names when 0.
// a cell's own replication count can fall short of the completed count (a replication that
// does not draw the cell's units), and a cell with fewer than two usable draws is left blank.
// given the completed count (done), locals wdbcshort (the number of rows, with a key and an
// observed estimate, resting on fewer draws than done) and wdbcfew (the fewest draws among
// them) report it, as wooldid_ricellwire's wdpcshort and wdpcmin do
void wooldid_bootcellwire(string scalar mname, real scalar isgt, string scalar accname,
                          real scalar obscol, real scalar secol,
                          real scalar pcol, real scalar lbcol, real scalar ubcol,
                          string scalar fam, real scalar lvl, real scalar zc, real scalar dfden,
                          | real scalar done)
{
  real matrix M, A
  string colvector mk
  string matrix cs
  real colvector v, use
  real scalar i, k, n, al, x, se, m0, m1, z0, pl, pu, kk2, r0, qbc, b, to, lo, hi, p, nshort, nmin
  transmorphic t
  M = st_matrix(mname)
  A = st_matrix(accname)
  cs = st_matrixcolstripe(accname)
  t = asarray_create()
  for (k = 1; k <= rows(cs); k++) asarray(t, cs[k, 2], k)
  mk = wooldid_bootcellkey(mname, isgt)
  al = (100 - lvl)/200
  nshort = 0
  nmin = .
  for (i = 1; i <= rows(M); i++) {
    M[i, secol] = .
    M[i, pcol] = .
    M[i, lbcol] = .
    M[i, ubcol] = .
    if (!asarray_contains(t, mk[i])) continue
    k = asarray(t, mk[i])
    b = M[i, obscol]
    if (b >= .) continue
    use = selectindex(A[., k] :< .)
    n = length(use)
    if (args() >= 13) {
      if (n < done) {
        nshort++
        if (n < nmin) nmin = n
      }
    }
    if (n < 2) continue
    v = sort(A[use, k], 1)
    se = sqrt(variance(v))
    if (se <= 0 | se >= .) continue
    M[i, secol] = se
    if (fam == "wald") {
      to = b / se
      M[i, pcol] = (dfden < . ? 2*ttail(dfden, abs(to)) : 2*normal(-abs(to)))
      M[i, lbcol] = b - zc*se
      M[i, ubcol] = b + zc*se
      continue
    }
    x = n*al
    lo = (x == floor(x) & x >= 1 ? (v[x] + v[min((x+1, n))])/2 : v[max((min((ceil(x), n)), 1))])
    x = n*(1-al)
    hi = (x == floor(x) & x >= 1 ? (v[x] + v[min((x+1, n))])/2 : v[max((min((ceil(x), n)), 1))])
    m0 = sum(v :<= 0)
    m1 = sum(v :>= 0)
    p = min((1, (2*min((m0, m1)))/n))
    if (fam == "bc") {
      // z0 ranks the displayed cell estimate b, as the coefficient families rank the
      // observed estimate (ties by wooldid_bootz0). The amevoid case is caught by the
      // b >= . guard above
      z0 = wooldid_bootz0(v, b)
      if (z0 >= .) continue
      pl = normal(2*z0 + invnormal(al))
      pu = normal(2*z0 + invnormal(1-al))
      lo = wooldid_bootqs(v, pl, 1)
      hi = wooldid_bootqs(v, pu, 1)
      r0 = m0/n
      if (r0 <= 0 | r0 >= 1) qbc = (r0 <= 0 ? 0 : 1)
      else qbc = normal(invnormal(r0) - 2*z0)
      p = min((1, 2*min((qbc, 1-qbc))))
    }
    M[i, pcol] = p
    M[i, lbcol] = lo
    M[i, ubcol] = hi
  }
  st_matrix(mname, M)
  if (args() >= 13) {
    st_local("wdbcshort", strofreal(nshort))
    st_local("wdbcfew", strofreal(nmin))
  }
}

void wooldid_bootpp(string scalar accname, real scalar ka, real scalar kb, real scalar lvl,
                    string scalar obsbname,
                    string scalar lbn, string scalar ubn, string scalar pn, string scalar cnt,
                    string scalar blbn, string scalar bubn, string scalar bpn, string scalar z0n)
{
  real matrix A, ob
  real colvector ok, d, v
  real scalar n, al, x, m0, m1, se, dob, z0, pl, pu, r0, qbc, kk2
  st_local(lbn, ".")
  st_local(ubn, ".")
  st_local(pn, ".")
  st_local(cnt, "0")
  st_local(blbn, ".")
  st_local(bubn, ".")
  st_local(bpn, ".")
  st_local(z0n, ".")
  A = st_matrix(accname)[., (ka, kb)]
  ok = rowmissing(A) :== 0
  if (sum(ok) < 2) return
  A = select(A, ok)
  d = A[., 1] :- A[., 2]
  v = sort(d, 1)
  n = rows(v)
  st_local(cnt, strofreal(n))
  se = sqrt(variance(v))
  if (se <= 0 | se >= .) return
  al = (100 - lvl)/200
  x = n*al
  if (x == floor(x) & x >= 1) st_local(lbn, strofreal((v[x] + v[min((x+1, n))])/2, "%21x"))
  else st_local(lbn, strofreal(v[max((min((ceil(x), n)), 1))], "%21x"))
  x = n*(1-al)
  if (x == floor(x) & x >= 1) st_local(ubn, strofreal((v[x] + v[min((x+1, n))])/2, "%21x"))
  else st_local(ubn, strofreal(v[max((min((ceil(x), n)), 1))], "%21x"))
  m0 = sum(v :<= 0)
  m1 = sum(v :>= 0)
  st_local(pn, strofreal(min((1, (2*min((m0, m1)))/n)), "%21x"))
  // the bias-corrected twin for this contrast. z0 is computed exactly as wooldid_bootci
  // computes it for a coefficient column - wooldid_bootz0, the share of contrast draws below
  // the observed contrast, pushed through invnormal - so a contrast row and a coefficient row
  // are bias-corrected by the same rule rather than by two rules that merely resemble each
  // other
  ob = st_matrix(obsbname)
  dob = ob[1, ka] - ob[1, kb]
  if (dob >= .) return
  z0 = wooldid_bootz0(v, dob)
  // guard exactly as wooldid_bootci does: invnormal() of 0 or 1 returns missing in Stata, so a
  // single missing test covers both degenerate tails. do not write `z0 <= -.' here intending
  // "minus infinity": in Mata `-.' is missing and `x <= .' is true for every real x, so such a
  // guard rejects every column and the BC contrast family comes out uniformly blank.
  if (z0 >= .) return
  st_local(z0n, strofreal(z0, "%21x"))
  pl = normal(2*z0 + invnormal(al))
  pu = normal(2*z0 + invnormal(1-al))
  st_local(blbn, strofreal(wooldid_bootqs(v, pl, 1), "%21x"))
  st_local(bubn, strofreal(wooldid_bootqs(v, pu, 1), "%21x"))
  r0 = m0/n
  if (r0 <= 0 | r0 >= 1) qbc = (r0 <= 0 ? 0 : 1)
  else qbc = normal(invnormal(r0) - 2*z0)
  st_local(bpn, strofreal(min((1, 2*min((qbc, 1-qbc)))), "%21x"))
}

void wooldid_bootpw(string scalar accname, real scalar ka, real scalar kb)
{
  real matrix A, dev, S
  real colvector ok
  A = st_matrix(accname)[., (ka, kb)]
  ok = rowmissing(A) :== 0
  if (sum(ok) < 2) {
    st_local("wdbse", ".")
    return
  }
  A = select(A, ok)
  dev = A :- mean(A)
  S = (dev' * dev) / (rows(A) - 1)
  st_local("wdbse", strofreal(sqrt(S[1,1] + S[2,2] - 2*S[1,2]), "%21x"))
}

// the bias-correction z0 = invnormal(share of the draws v below b), a draw tied with b
// (wooldid_tietol) counting half below and half above. v holds the non-missing draws. Every
// draw strictly on one side gives a share of 0 or 1, where invnormal() returns missing, which
// the callers read as an undefined z0; a missing b returns missing as well
real scalar wooldid_bootz0(real colvector v, real scalar b)
{
  real colvector d
  real scalar tol
  if (b >= .) return(.)
  tol = wooldid_tietol(b)
  d = v :- b
  return(invnormal((sum(d :< -tol) + 0.5*sum(abs(d) :<= tol))/rows(v)))
}

// order statistic at probability p under bstat's rule (integer n*p: the average of the
// adjacent order statistics; otherwise the ceil(n*p) order statistic) - the rule the
// percentile interval uses, shared by every bias-corrected endpoint (a plain
// v[ceil(n*p)] rule disagrees with bstat whenever z0 = 0 and n*alpha is integral,
// i.e. at exactly half the draws below the comparator).
// bc = 1 at the bias-corrected and BCa endpoints: there p is normal(2*z0 + invnormal(alpha)),
// which at z0 = 0 returns alpha only to rounding, so an n*p that should be the integer n*alpha
// lands a few ulps off it and the last bit picked between the averaged and the single order
// statistic. An n*p within the tie tolerance of an integer counts as that integer, so at z0 = 0
// the endpoints are the percentile rule's. Elsewhere (the simultaneous-band quantiles) the exact
// test is kept
real scalar wooldid_bootqs(real colvector v, real scalar p, | real scalar bc)
{
  real scalar n, x, xr
  n = rows(v)
  x = n*p
  if (args() >= 3) {
    if (bc == 1) {
      xr = round(x)
      if (xr >= 1 & abs(x - xr) <= wooldid_tietol(xr)) return((v[xr] + v[min((xr+1, n))])/2)
    }
  }
  if (x == floor(x) & x >= 1) return((v[x] + v[min((x+1, n))])/2)
  return(v[max((min((ceil(x), n)), 1))])
}
// CI flavors per column: normal (obs +/- zc*se), percentile (classic Stata
// rule, pinned vs bstat at even AND odd rep counts), bias-corrected (order-statistic
// endpoints at p_adj under the same order-statistic rule as the percentile family,
// bstat's, so the two coincide at z0 = 0) with z0 computed
// against the observed estimate.
// Columns with fewer than 2 available reps or zero dispersion post missing.
void wooldid_bootci(string scalar accname, string scalar obsbname, real scalar lvl, string scalar cinname, string scalar cipname, string scalar cibname, string scalar cippname, string scalar cbpname, string scalar z0name, real scalar dfden)
{
  real matrix A, cin, cip, cib, cipp, cbp
  real rowvector obs, z0v
  real colvector v, use
  real scalar K, kcol, al, zc, nn, se, z0, x, lo, fr, kk2, pl, pu, m0, m1, r0, qbc
  A = st_matrix(accname)
  obs = st_matrix(obsbname)
  K = cols(A)
  al = (100 - lvl)/200
  zc = (dfden < . ? invt(dfden, 1 - al) : invnormal(1 - al))
  cin = J(2, K, .)
  cip = J(2, K, .)
  cib = J(2, K, .)
  cipp = J(1, K, .)
  cbp = J(1, K, .)
  z0v = J(1, K, .)
  for (kcol = 1; kcol <= K; kcol++) {
    use = selectindex(A[., kcol] :< .)
    nn = length(use)
    if (nn < 2) continue
    v = sort(A[use, kcol], 1)
    se = sqrt(variance(v))
    if (se <= 0 | se >= .) continue
    cin[1, kcol] = obs[kcol] - zc*se
    cin[2, kcol] = obs[kcol] + zc*se
    // percentile: the classic Stata rule (integer n*p: average adjacent order
    // statistics; otherwise the ceil(n*p) order statistic) - pinned vs bstat at
    // both even and odd replication counts
    x = nn*al
    if (x == floor(x) & x >= 1) cip[1, kcol] = (v[x] + v[min((x+1, nn))])/2
    else cip[1, kcol] = v[max((min((ceil(x), nn)), 1))]
    x = nn*(1-al)
    if (x == floor(x) & x >= 1) cip[2, kcol] = (v[x] + v[min((x+1, nn))])/2
    else cip[2, kcol] = v[max((min((ceil(x), nn)), 1))]
    // equal-tailed percentile p at the null theta = 0: the exact inversion of the percentile
    // interval built directly above, and the reason it is computed here rather than alongside
    // it - same selection, same nn, same guards, so the two cannot drift apart. Weak
    // inequalities on both counts, which is what makes "v[j] > 0 <=> j > m0" hold and with it
    // the count-to-order-statistic duality; a draw sitting exactly at the null therefore counts
    // against neither side.
    // No add-one, on the statistical argument: the randomization-inference engine's (1+#)/(n+1) is the
    // Monte-Carlo-null convention, where the observed statistic legitimately joins a reference
    // set drawn under the null. These draws are resampled under the sample, so there is no such
    // set for it to join.
    //
    // Duality is near-exact but not exact, and it is worth being precise about why. The
    // interval rule directly above averages two adjacent order statistics when nn*al is an
    // integer, and no count-based p can be exactly dual to an averaged endpoint, so a boundary
    // disagreement is possible under any convention. Over 35,646 constructed cases (levels
    // 90/95/99 x nn in {39,40,99,100} x the full enumeration of M draws at -1, Z draws exactly
    // at the null and the rest at +1, which puts the averaged endpoint on the null on purpose)
    // the convention below disagrees 6 times, against 36 for the standard two-sided add-one
    // 2*(1+min(m0,m1))/(nn+1). The weak inequalities earn that margin - they are the reason a
    // draw exactly at the null counts against neither side, which is where add-one does its
    // damage.
    //
    // Consequence to document: p can print as exactly 0, meaning no completed replication fell
    // on the far side of the null; the resolution is 2/nn. The p is level-independent, so it is
    // not recomputed when level() moves. It reads the raw draws, so the observed estimate
    // does not touch it; the observed estimate feeds only the bias-corrected z0 below.
    m0 = sum(v :<= 0)
    m1 = sum(v :>= 0)
    cipp[1, kcol] = min((1, (2*min((m0, m1)))/nn))
    z0 = wooldid_bootz0(v, obs[kcol])
    if (z0 >= .) continue
    z0v[kcol] = z0
    pl = normal(2*z0 + invnormal(al))
    pu = normal(2*z0 + invnormal(1-al))
    cib[1, kcol] = wooldid_bootqs(v, pl, 1)
    cib[2, kcol] = wooldid_bootqs(v, pu, 1)
    // the BC p-value: the dual of the interval just built, obtained by solving for the
    // level at which a BC endpoint lands exactly on the null. The endpoint at one-sided
    // level q is v[ceil(nn*normal(2*z0 + invnormal(q)))], so it reaches 0 when
    // normal(2*z0 + invnormal(q)) equals r0, the rank of 0 among the draws - giving
    // q = normal(invnormal(r0) - 2*z0) and the two-sided p = 2*min(q, 1-q). With z0 = 0
    // this collapses to the plain percentile p, which is the right degenerate behaviour.
    // r0 uses the same weak inequality the percentile p uses, so a draw exactly at the
    // null counts the same way in both. r0 at 0 or 1 sends invnormal to -/+ infinity and
    // the p to 0, matching the percentile p's floor rather than inventing a different one
    r0 = sum(v :<= 0)/nn
    if (r0 <= 0 | r0 >= 1) qbc = (r0 <= 0 ? 0 : 1)
    else qbc = normal(invnormal(r0) - 2*z0)
    cbp[1, kcol] = min((1, 2*min((qbc, 1-qbc))))
  }
  st_matrix(cinname, cin)
  st_matrix(cipname, cip)
  st_matrix(cibname, cib)
  st_matrix(cippname, cipp)
  st_matrix(cbpname, cbp)
  st_matrix(z0name, z0v)
}


// ============================================================================
// bootstrap tail record for the percentile family: per column, the
// shares of draws at or below / at or above 0 (P_lo, P_hi), the Monte-Carlo standard
// error of the percentile p (2*min rule: doubled) and its level() Clopper-Pearson interval
void wooldid_bootptails(string scalar accname, string scalar obsbname, real scalar lvl, string scalar outname)
{
  real matrix A, out
  real colvector v
  real scalar K, k, n, m0, m1, cc, qq, al2, cpl, cph
  A = st_matrix(accname)
  K = cols(A)
  out = J(5, K, .)
  al2 = (100 - lvl)/200
  for (k = 1; k <= K; k++) {
    v = select(A[., k], A[., k] :< .)
    n = rows(v)
    if (n < 2) continue
    m0 = sum(v :<= 0)
    m1 = sum(v :>= 0)
    out[1, k] = m0/n
    out[2, k] = m1/n
    cc = min((m0, m1))
    qq = cc/n
    out[3, k] = 2*sqrt(qq*(1 - qq)/n)
    cpl = (cc <= 0 ? 0 : invibeta(cc, n - cc + 1, al2))
    cph = (cc >= n ? 1 : invibeta(cc + 1, n - cc, 1 - al2))
    out[4, k] = min((1, 2*cpl))
    out[5, k] = min((1, 2*cph))
  }
  st_matrix(outname, out)
}

// the BCa family. Per column: z0 as wooldid_bootci computes it
// (wooldid_bootz0, the rank of the observed estimate among the draws), the
// acceleration a from the delete-one-cluster jackknife estimates theta_g (Efron 1987:
// a = sum(m - theta_g)^3 / (6 [sum(m - theta_g)^2]^1.5), m the jackknife mean; missing
// rows - failed fits - are dropped), the endpoints at the BCa-adjusted levels
// alpha_j = Phi(z0 + (z0 + z_j)/(1 - a (z0 + z_j))) by the same order-statistic rule
// (wooldid_bootqs), and the p that inverts the interval at the null: with r0 the rank
// of 0 among the draws, w = (Phi^-1(r0) - z0)/(1 + a (Phi^-1(r0) - z0)), q = Phi(w - z0),
// p = 2 min(q, 1 - q) (a = 0 gives the BC p exactly). Columns with fewer than 2 draws,
// zero dispersion, a degenerate z0 or fewer than 3 jackknife fits post missing
void wooldid_bootbca(string scalar accname, string scalar obsbname,
                     string scalar jkname, real scalar lvl,
                     string scalar ciname, string scalar pname, string scalar aname)
{
  real matrix A, JK, ci
  real rowvector ob, p, av
  real colvector v, use, th
  real scalar K, k, nn, al, z0, a, d2, d3, w, q, r0, zr
  A = st_matrix(accname)
  JK = st_matrix(jkname)
  ob = st_matrix(obsbname)
  K = cols(A)
  al = (100 - lvl)/200
  ci = J(2, K, .)
  p = J(1, K, .)
  av = J(1, K, .)
  for (k = 1; k <= K; k++) {
    use = selectindex(A[., k] :< .)
    nn = length(use)
    if (nn < 2) continue
    v = sort(A[use, k], 1)
    if (sqrt(variance(v)) <= 0) continue
    z0 = wooldid_bootz0(v, ob[k])
    if (z0 >= .) continue
    if (cols(JK) < k) continue
    th = select(JK[., k], JK[., k] :< .)
    if (rows(th) < 3) continue
    d2 = sum((mean(th) :- th):^2)
    d3 = sum((mean(th) :- th):^3)
    if (d2 <= 0) continue
    a = d3 / (6 * d2^1.5)
    w = z0 + invnormal(al)
    if (1 - a*w <= 0) continue
    ci[1, k] = wooldid_bootqs(v, normal(z0 + w/(1 - a*w)), 1)
    w = z0 + invnormal(1 - al)
    if (1 - a*w <= 0) continue
    ci[2, k] = wooldid_bootqs(v, normal(z0 + w/(1 - a*w)), 1)
    r0 = sum(v :<= 0)/nn
    if (r0 <= 0 | r0 >= 1) q = (r0 <= 0 ? 0 : 1)
    else {
      zr = invnormal(r0) - z0
      if (1 + a*zr <= 0) continue
      w = zr/(1 + a*zr)
      q = normal(w - z0)
    }
    p[k] = min((1, 2*min((q, 1 - q))))
    // recorded last, so e(boot_accel) is non-missing only where the whole family exists
    av[k] = a
  }
  st_matrix(ciname, ci)
  st_matrix(pname, p)
  st_matrix(aname, av)
}

// the BCa twin for ONE pairwise contrast: contrast draws d_r = b_r[ka] - b_r[kb], the
// observed contrast for z0, the jackknife contrasts for the acceleration
void wooldid_bootppa(string scalar accname, real scalar ka, real scalar kb, real scalar lvl,
                     string scalar obsbname, string scalar jkname,
                     string scalar lbn, string scalar ubn, string scalar pn)
{
  real matrix A, ob, JK
  real colvector ok, v, th
  real scalar n, al, z0, a, d2, d3, w, q, r0, zr, dob, lo, hi
  st_local(lbn, ".")
  st_local(ubn, ".")
  st_local(pn, ".")
  A = st_matrix(accname)[., (ka, kb)]
  ok = rowmissing(A) :== 0
  if (sum(ok) < 2) return
  A = select(A, ok)
  v = sort(A[., 1] :- A[., 2], 1)
  n = rows(v)
  if (sqrt(variance(v)) <= 0) return
  ob = st_matrix(obsbname)
  dob = ob[1, ka] - ob[1, kb]
  if (dob >= .) return
  z0 = wooldid_bootz0(v, dob)
  if (z0 >= .) return
  JK = st_matrix(jkname)
  if (cols(JK) < max((ka, kb))) return
  JK = JK[., (ka, kb)]
  ok = rowmissing(JK) :== 0
  if (sum(ok) < 3) return
  th = select(JK[., 1] :- JK[., 2], ok)
  d2 = sum((mean(th) :- th):^2)
  d3 = sum((mean(th) :- th):^3)
  if (d2 <= 0) return
  a = d3 / (6 * d2^1.5)
  al = (100 - lvl)/200
  w = z0 + invnormal(al)
  if (1 - a*w <= 0) return
  lo = wooldid_bootqs(v, normal(z0 + w/(1 - a*w)), 1)
  w = z0 + invnormal(1 - al)
  if (1 - a*w <= 0) return
  hi = wooldid_bootqs(v, normal(z0 + w/(1 - a*w)), 1)
  r0 = sum(v :<= 0)/n
  if (r0 <= 0 | r0 >= 1) q = (r0 <= 0 ? 0 : 1)
  else {
    zr = invnormal(r0) - z0
    if (1 + a*zr <= 0) return
    q = normal(zr/(1 + a*zr) - z0)
  }
  st_local(lbn, strofreal(lo, "%21x"))
  st_local(ubn, strofreal(hi, "%21x"))
  st_local(pn, strofreal(min((1, 2*min((q, 1 - q)))), "%21x"))
}

// Randomization-inference kernels. Every quantity here treats the
// replication draws as NULL draws: nothing is recentred by the observed value, and the
// observed statistic is ranked among them. Conventions:
//  - tail p: EQUAL-TAILED, p = min(1, 2*min(P_lo, P_hi)), P_lo = (1 + #{s_r <= s_obs})
//    /(n + 1), P_hi = (1 + #{s_r >= s_obs})/(n + 1) for sampled draws (the add-one
//    Monte-Carlo-null convention); plain shares #{.}/n when
//    the element is present in every one of the M enumerated assignments (the observed
//    assignment is then a member of its own reference set). One convention for every
//    surface, including the legacy e(ri_p_<est>) scalars.
//    Every comparison of a draw with s_obs (or W_obs, |t_obs|) applies the tie rule of
//    wooldid_tietol: a draw within its tolerance counts as equal.
//  - interval: the SHIFT interval [b - q_hi, b - q_lo], on the statistic's scale (times
//    se_obs when the statistic is a t-ratio). For sampled draws q_lo and q_hi are the k-th
//    smallest and k-th largest draw, k = floor(al*(n + 1)) (wooldid_rik), so the interval
//    excludes 0 exactly when the add-one p is at most 2*al; a q that ties s_obs
//    (wooldid_tietol) is s_obs itself, and the endpoint built from it is 0 (wooldid_ritouch).
//    Below k = 1 (n + 1 < 1/al) no sampled p can reach 2*al and the endpoints are missing.
//    Under an enumeration q are the equal-tailed quantiles of the null draws by
//    wooldid_bootci's order-statistic rule (wooldid_riq). It inverts the equal-tailed
//    test under the fixed-zero-null pivotality approximation (NOT Conley-Taber, whose
//    reference comes from placebo onsets among never-treated units only) - it is NOT a
//    sharp-null randomization-test inversion, which would rerandomize adjusted outcomes
//    at every candidate value; the help carries that hedge.
//  - quadratic-form statistics (across-subgroup equality)
//    are one-sided upper-tail on a FIXED metric: the randomization-distribution covariance of the
//    draws (replications plus the observed comparator row, listwise complete; under a
//    complete exact enumeration the enumerated rows alone, the observed assignment being
//    one of them), so W_obs and every W_r are exchangeable under the null. No per-replication covariance is
//    consumed, so the tests exist in both the coefficient and the t-ratio modes.
//  - riabs (absp = 1): the absolute-value convention instead - p = #{|s_r| >= |s_obs|}
//    with the same add-one / plain-share rule - and the interval its symmetric dual,
//    [b - q, b + q] with q the level/100 quantile of |s_r| under an enumeration and, for
//    sampled draws, the k-th largest |s_r|, k = floor(2*al*(n + 1)), with the same tie and
//    k = 0 rules (the earlier convention of the legacy e(ri_p_<est>) scalars). The null
//    band and the off-centre guard stay on the signed equal-tailed quantiles (wooldid_riq)
//    in both conventions and for both kinds of draws. riside() keeps the two-sided
//    interval, each endpoint the dual of the one-sided p at al.
// Row layout of the 13-row per-element kernel: 1 n, 2 s_obs, 3 p, 4 qlo, 5 qhi, 6 sd,
// 7 lb, 8 ub, 9 se_shift, 10 offcentre flag, 11 bandlo, 12 bandhi (the signed level()
// quantiles of the null draws), 13 live
// PRECONDITION: v must be SORTED ASCENDING and free of missing. This
// function never sorts and never checks, so an unsorted v returns a different element of
// the vector - silently, with no missing and no error. wooldid_ritail's select()+sort is
// what establishes the precondition; it is not a tidiness step. The rule is x = n*pr; if x
// is a positive integer, the average of order statistics x and x+1, else order statistic
// ceil(x), clamped to [1, n] - deliberately the SAME rule wooldid_bootci uses and that
// wooldid_bootcellwire re-implements inline, so the randomization-inference shift interval
// under an enumeration, the null band, and the bootstrap percentile interval estimate the same
// quantile the same way. Three copies of one rule: they must move together or they decouple
// silently at small n. The shift interval for sampled draws does not use it (wooldid_rik).
// An empty v (a run in which no replication completed) has no quantile and returns missing.
real scalar wooldid_riq(real colvector v, real scalar pr)
{
  real scalar n, x
  n = rows(v)
  if (n == 0) return(.)
  x = n*pr
  if (x == floor(x) & x >= 1) return((v[x] + v[min((x+1, n))])/2)
  return(v[max((min((ceil(x), n)), 1))])
}

// the order-statistic count of the shift interval for sampled draws: k = floor(a*(n + 1)), the
// number of draws in a tail at which the add-one share (1 + m)/(n + 1) still reaches a. An
// a*(n + 1) within the tie tolerance of a whole number counts as that number, so the binary
// rounding of a (.025 is not exact) cannot lose one where a*(n + 1) is whole, as at n = 39
real scalar wooldid_rik(real scalar a, real scalar n)
{
  real scalar x, xr
  x = a*(n + 1)
  xr = round(x)
  if (abs(x - xr) <= wooldid_tietol(xr)) return(xr)
  return(floor(x))
}

// sampled draws: an endpoint e built from a quantile q (kernel row 4 or 5) that wooldid_ritail
// set to s_obs (the order statistic tied s_obs) is exactly 0, whatever arithmetic the caller used
// to place the interval about its displayed estimate (times se_obs under ritstat, about a
// displayed contrast or cell), so an interval whose p does not reject touches 0
real scalar wooldid_ritouch(real scalar e, real scalar q, real scalar s)
{
  if (e < . & s < . & q == s) return(0)
  return(e)
}

// Is the OBSERVED assignment's own replication among the rows that form this element's
// reference set, and does it carry the observed statistic? Both halves matter: presence
// alone would let a present-but-unequal row report m = 0, i.e. p = 0, where even the
// add-one form floors at 1/(n+1). M >= . means "not an enumeration" (sampled draws keep
// the documented add-one convention even when a shuffle happens to redraw the observed
// assignment); orow = 0 means the generator had no identity column to point at. The
// bounds are tested in a separate statement ahead of any subscript, so this does not
// depend on whether & evaluates its right operand.
// Two ways this returns 0 for a reason other than non-membership, none signalled here:
// (a) a comparator whose width differs from Am's falls back to the add-one convention -
// Am is overloaded, and the declared signature hides it: a column vector of statistics from
// wooldid_ristat/ricellwire, an R x 2 difference column from wooldid_ripw, or an
// R x m matrix from wooldid_riqf - cm is always one row of the same width;
// (b) a missing value in either row. "Carries the observed statistic" is the tie rule
// (wooldid_tietol) on every column. wooldid_rirun fills the observed assignment's row
// from the comparator itself, and the estimand-keyed statistics are held in tempname
// SCALARS rather than locals so that a decimal round trip cannot move them, so on every
// caller below the row equals the comparator exactly and the tolerance is slack; it decides
// only for a row that reaches this function along a different arithmetic path.
// Every remaining case degrades toward add-one, i.e. conservative, never
// anti-conservative.
real scalar wooldid_rimemb(real matrix Am, real rowvector cm, real scalar M,
                             real scalar orow)
{
  if (M >= . | orow < 1 | orow > rows(Am)) return(0)
  if (cols(Am) != cols(cm)) return(0)
  if (hasmissing(cm) | hasmissing(Am[orow, .])) return(0)
  return(all(abs(Am[orow, .] :- cm) :<= wooldid_tietol(cm)))
}

real rowvector wooldid_ritail(real colvector draws, real scalar sobs, real scalar exact,
                                real scalar memb, real scalar al, real scalar zc,
                                real scalar absp, | real scalar smp)
{
  // absp is the CONVENTION CODE: 0 equal-tailed, 1 absolute add-one (riabs), 3 left
  // one-sided, 4 right one-sided (riside()); code 2 is not used.
  // smp = 1 for sampled draws (no riexact): rows 4-5 are then the k-th order statistics
  // (wooldid_rik) instead of the wooldid_riq quantiles; an enumeration passes 0 or nothing.
  // Rows 14-18 of the returned vector: 14 P_lo and 15 P_hi (the one-sided shares under the
  // add-one / plain-share rule), 16 se_p (the Monte-Carlo standard error of the reported p's
  // underlying share, doubled under the equal-tailed 2*min rule), 17-18 the Clopper-Pearson
  // interval of that share at level() (doubled and capped at 1 under equal-tailed)
  real colvector v, va
  real scalar n, qlo, qhi, m0, m1, plo, phi, qa, ma, cc, qq, al2, cpl, cph, mult, tl
  real scalar kd, qd, qu
  real rowvector out
  if (args() < 8) smp = 0
  out = J(1, 18, .)
  out[13] = 0
  v = select(draws, draws :< .)
  n = rows(v)
  out[1] = n
  if (n < 2 | sobs >= .) return(out)
  v = sort(v, 1)
  out[2] = sobs
  out[6] = (exact ? sqrt(variance(v)*(n-1)/n) : sqrt(variance(v)))
  qlo = wooldid_riq(v, al)
  qhi = wooldid_riq(v, 1 - al)
  out[11] = qlo
  out[12] = qhi
  // a draw within the tie tolerance of sobs counts as equal to it in each tail (wooldid_tietol)
  tl = wooldid_tietol(sobs)
  m0 = sum(v :<= sobs + tl)
  m1 = sum(v :>= sobs - tl)
  ma = sum(abs(v) :>= abs(sobs) - tl)
  // `exact' is completeness and governs the population-SD convention below. `memb' is
  // membership - the observed statistic is one of the n reference values - which is what the
  // share convention turns on. The add-one form exists to inject an observed statistic the
  // reference set does not contain; where the set already contains it, adding it again counts it
  // twice and doubles the floor. Callers set memb only under an enumeration, and only after
  // checking that the observed row's value lies within the tie tolerance of sobs
  // (wooldid_rimemb).
  if (exact | memb) {
    plo = m0/n
    phi = m1/n
  }
  else {
    plo = (1 + m0)/(n + 1)
    phi = (1 + m1)/(n + 1)
  }
  out[14] = plo
  out[15] = phi
  mult = 1
  if (absp == 1) {
    // absolute-value convention: the level/100 quantile of |s_r| on each side; for sampled
    // draws the k-th largest |s_r|, k = floor(2*al*(n + 1)), missing at k = 0, and |s_obs|
    // itself where it ties |s_obs|. The sort is made on both paths: Mata's sort() moves
    // c(sortrngstate), which later tied sorts read
    va = sort(abs(v), 1)
    if (smp) {
      kd = wooldid_rik(2*al, n)
      qa = .
      if (kd >= 1) qa = va[n + 1 - kd]
      if (qa < . & abs(qa - abs(sobs)) <= tl) qa = abs(sobs)
    }
    else qa = wooldid_riq(va, 1 - 2*al)
    out[3] = (exact | memb ? ma/n : (1 + ma)/(n + 1))
    out[4] = -qa
    out[5] = qa
    cc = ma
  }
  else {
    if (smp) {
      // sampled draws: the k-th smallest and k-th largest draw, k = floor(al*(n + 1)),
      // missing at k = 0; a draw that ties s_obs is s_obs itself
      kd = wooldid_rik(al, n)
      qd = .
      qu = .
      if (kd >= 1) {
        qd = v[kd]
        qu = v[n + 1 - kd]
      }
      if (qd < . & abs(qd - sobs) <= tl) qd = sobs
      if (qu < . & abs(qu - sobs) <= tl) qu = sobs
      out[4] = qd
      out[5] = qu
    }
    else {
      out[4] = qlo
      out[5] = qhi
    }
    if (absp == 3) {
      out[3] = plo
      cc = m0
    }
    else if (absp == 4) {
      out[3] = phi
      cc = m1
    }
    else {
      out[3] = min((1, 2*min((plo, phi))))
      cc = min((m0, m1))
      mult = 2
    }
  }
  // Monte-Carlo precision of the reported p: the standard error and the level()
  // Clopper-Pearson interval of the underlying share cc/n (Stata's permute and ritest
  // report both); under the equal-tailed 2*min rule both are doubled, the upper end
  // capped at 1
  // under an enumeration the shares are exact, not Monte-Carlo estimates, so rows 16-18 keep
  // the missing they were initialised to - an enumeration that lost assignments is still
  // deterministic, so its shares carry no sampling error either. the only element under
  // riexact that still gets a binomial SE is one whose observed row is genuinely absent -
  // the same element that takes the add-one form.
  if (!exact & !memb) {
    qq = cc/n
    out[16] = mult*sqrt(qq*(1 - qq)/n)
    al2 = al
    cpl = (cc <= 0 ? 0 : invibeta(cc, n - cc + 1, al2))
    cph = (cc >= n ? 1 : invibeta(cc + 1, n - cc, 1 - al2))
    out[17] = min((1, mult*cpl))
    out[18] = min((1, mult*cph))
  }
  // the shift interval takes the estimate's sampling error to have the NULL randomization
  // distribution, which presumes that distribution is centred at zero. When its central
  // band excludes 0 the presumption fails (a quantity that is non-zero under reassigned
  // onsets - e.g. an ame row carrying a baseline dose slope - or a probabilities design
  // far from the observed assignment) and the interval would not even contain the
  // estimate: it is left blank and flagged (row 10); the rank p-value stands
  if (qlo > 0 | qhi < 0) out[10] = 1
  else {
    out[7] = sobs - out[5]
    out[8] = sobs - out[4]
    // row 9 is the standard error implied by inverting the reported shift interval,
    // (q_hi - q_lo)/(2*z(level)), on the statistic's scale. It is not the dispersion of the
    // null draws (that is row 6, e(ri_sd)) and not an analytic SE. It is published under
    // its own name, e(ri_se_shift), and deliberately not posted into e(V) or e(se); the
    // bootstrap side publishes no interval-implied SE at all. It inherits the off-centre
    // guard: when row 10 fires, rows 7, 8 and 9 stay missing together, because an SE implied
    // by an interval that was refused is meaningless - the SE column vanishing there is the
    // design, not a bug
    if (zc < . & zc > 0) out[9] = (out[5] - out[4])/(2*zc)
  }
  out[13] = 1
  return(out)
}

// per-column kernel over the accumulator. Non-studentized: s_r = b_r, s_obs = the observed
// estimate (the comparator). Studentized (seaccname != ""): s_r = b_r/se_r, s_obs = b/se
// from the observed run's own e(b) and e(V) diagonal. The interval is always placed about
// the DISPLAYED estimate ob. M is the number of enumerated assignments (. when sampled).
// Every element the observed run estimated rests on the same completed replications
// (wooldid_rirun fails a replication whole), so under an enumeration exk is "no
// assignment failed" and memb is "the observed assignment completed"
void wooldid_ristat(string scalar accname, string scalar seaccname, string scalar obsbname,
                      string scalar cmpname, string scalar cmpsename, string scalar exclname,
                      real scalar lvl, real scalar M, real scalar orow, real scalar absp,
                      string scalar outname)
{
  real matrix A, S, out
  real rowvector ob, cm, cs, ex, row
  real colvector s
  real scalar K, k, r, al, zc, sobs, ts, exk, memb
  A = st_matrix(accname)
  ob = st_matrix(obsbname)
  cm = st_matrix(cmpname)
  ex = st_matrix(exclname)
  ts = (seaccname != "")
  if (ts) {
    S = st_matrix(seaccname)
    cs = st_matrix(cmpsename)
  }
  K = cols(A)
  al = (100 - lvl)/200
  zc = invnormal(1 - al)
  out = J(18, K, .)
  out[13, .] = J(1, K, 0)
  for (k = 1; k <= K; k++) {
    if (ex[1, k] != 0) continue
    if (!ts) {
      s = A[., k]
      sobs = cm[1, k]
    }
    else {
      // s is kept at FULL replication length on purpose, with holes for replications whose
      // SE is unusable, rather than compressed to the usable draws: orow is a positional
      // index into wooldid_rix's assignment columns, so s, A and the accumulator rows
      // must stay in 1:1 replication order all the way to wooldid_rimemb below.
      // wooldid_ritail does its own select() internally, so compressing here - the
      // obvious tidy-up, and exactly what ritail itself does - is not an optimisation but
      // a silent change of WHICH replication membership is tested against, and hence of the
      // share convention. The sibling call sites in wooldid_ripw and wooldid_ricellwire
      // carry the same note
      s = J(rows(A), 1, .)
      for (r = 1; r <= rows(A); r++) {
        if (A[r, k] < . & S[r, k] < . & S[r, k] > 0) s[r] = A[r, k]/S[r, k]
      }
      if (cs[1, k] >= . | cs[1, k] <= 0 | cm[1, k] >= .) sobs = .
      else sobs = cm[1, k]/cs[1, k]
    }
    // exk is completeness, memb is membership - the observed assignment's own row survived for
    // this element and carries sobs. An enumeration that lost some assignments keeps the exact
    // share over the ones that completed; the add-one form is for a reference set that does not
    // contain the observed statistic.
    exk = (M < . & sum(s :< .) == M)
    memb = wooldid_rimemb(s, sobs, M, orow)
    row = wooldid_ritail(s, sobs, exk, memb, al, zc, absp, (M >= .))
    if (row[13] == 1 & row[10] != 1) {
      if (!ts) {
        row[7] = ob[1, k] - row[5]
        row[8] = ob[1, k] - row[4]
      }
      else {
        row[7] = ob[1, k] - row[5]*cs[1, k]
        row[8] = ob[1, k] - row[4]*cs[1, k]
        row[9] = row[9]*cs[1, k]
      }
      if (M >= .) {
        row[7] = wooldid_ritouch(row[7], row[5], row[2])
        row[8] = wooldid_ritouch(row[8], row[4], row[2])
      }
    }
    out[., k] = row'
  }
  st_matrix(outname, out)
}

// contrast kernel: d_r = b_r[ka] - b_r[kb] over listwise-complete rows, ranked against
// the comparator's difference; the interval about the displayed difference dobs
void wooldid_ripw(string scalar accname, string scalar cmpname, real scalar ka, real scalar kb,
                    real scalar dobs, real scalar lvl, real scalar M, real scalar orow,
                    real scalar absp, string scalar outname)
{
  real matrix A
  real rowvector cm, row
  real colvector ok, d
  real scalar al, zc, sobs, exk, memb
  A = st_matrix(accname)[., (ka, kb)]
  cm = st_matrix(cmpname)
  ok = rowmissing(A) :== 0
  d = select(A[., 1] :- A[., 2], ok)
  sobs = cm[1, ka] - cm[1, kb]
  al = (100 - lvl)/200
  zc = invnormal(1 - al)
  // membership, not completeness. A is the R x 2 slice with every replication row kept, so the
  // observed row indexes it directly; a row missing on either column gives a missing
  // difference and fails the test.
  exk = (M < . & rows(d) == M)
  memb = wooldid_rimemb(A[., 1] :- A[., 2], sobs, M, orow)
  row = wooldid_ritail(d, sobs, exk, memb, al, zc, absp, (M >= .))
  if (row[13] == 1 & row[10] != 1 & dobs < .) {
    row[7] = dobs - row[5]
    row[8] = dobs - row[4]
    if (M >= .) {
      row[7] = wooldid_ritouch(row[7], row[5], row[2])
      row[8] = wooldid_ritouch(row[8], row[4], row[2])
    }
  }
  else {
    row[7] = .
    row[8] = .
    row[9] = .
  }
  st_matrix(outname, row')
}

// fixed-metric quadratic form. cols: the accumulator columns of the statistic's
// coefficients; C: the constraint matrix (q x m; the
// chain contrast for an equality test). Sigma is the covariance of the listwise-complete
// replication rows PLUS the comparator row over those columns; the metric is
// correlation-normalised with a relative-rank guard, and a rejected metric
// posts p = . (never a residual-rank p). W_r = (C a_r)' (C Sigma C')^-1 (C a_r), W_obs the
// same on the comparator; p is the upper tail, add-one unless every M assignments
// contributed. Outputs: locals p, n, wobs; matrix outW = the W_r column (missing rows kept)
void wooldid_riqf(string scalar accname, string scalar cmpname, string scalar colslist,
                    string scalar Cname, real scalar M, real scalar orow, string scalar outp,
                    string scalar outn, string scalar outwobs, string scalar outW)
{
  real matrix A, CC, Cm, R, Si, dev
  real rowvector idx, cm, sc, ev
  real colvector ok, Wr, d
  real scalar n, r, Wobs, nex, exk, memb
  st_local(outp, ".")
  st_local(outn, "0")
  st_local(outwobs, ".")
  idx = strtoreal(tokens(colslist))
  A = st_matrix(accname)[., idx']
  cm = st_matrix(cmpname)[1, idx']
  Cm = st_matrix(Cname)
  Wr = J(rows(A), 1, .)
  st_matrix(outW, Wr)
  if (hasmissing(cm)) return
  ok = rowmissing(A) :== 0
  n = sum(ok)
  st_local(outn, strofreal(n))
  if (n < 2) return
  // the observed assignment is already one of the rows whenever its own replication
  // survived listwise on the tested columns - which is what the appending, and the share,
  // turn on. Appending it there would count it twice: it shrinks the metric and, since that
  // row's W equals W_obs identically, guarantees nex >= 1. exk is the completeness flag.
  exk = (M < . & n == M)
  memb = wooldid_rimemb(A, cm, M, orow)
  CC = (exk | memb ? select(A, ok) : select(A, ok) \ cm)
  dev = CC :- mean(CC)
  R = Cm * ((dev' * dev) / (rows(CC) - 1)) * Cm'
  R = (R + R')/2
  sc = sqrt(diagonal(R))'
  if (min(sc) <= 0 | missing(sc)) return
  R = R :/ (sc' * sc)
  ev = symeigenvalues(R)
  if (min(ev) < -1e-8*max(abs(ev)) | max(ev) <= 0 | min(ev) < 1e-8*max(ev)) return
  Si = invsym(R) :/ (sc' * sc)
  d = Cm * cm'
  Wobs = d' * Si * d
  if (Wobs < 0 | Wobs >= .) return
  for (r = 1; r <= rows(A); r++) {
    if (!ok[r]) continue
    d = Cm * A[r, .]'
    Wr[r] = d' * Si * d
  }
  st_matrix(outW, Wr)
  // a W_r within the tie tolerance of W_obs counts as reaching it (wooldid_tietol)
  nex = sum(select(Wr, Wr :< .) :>= Wobs - wooldid_tietol(Wobs))
  st_local(outwobs, strofreal(Wobs, "%21x"))
  // the share turns on membership too - the comparator is not appended above whenever the
  // observed assignment's own row survived, so adding it back into the tail count here would
  // count it twice
  if (exk | memb) st_local(outp, strofreal(nex/n, "%21x"))
  else st_local(outp, strofreal((1 + nex)/(n + 1), "%21x"))
}

// the bootstrap twin of wooldid_riqf. Draws A (rows = replications,
// listwise complete on the tested columns) are recentred at the OBSERVED estimates b0,
// the metric is the bootstrap covariance of the draws about
// their mean (the same listwise covariance e(V_boot) carries for those columns, with
// wooldid_riqf's correlation-normalised eigen guard), W_r = (Cm (b_r - b0))' S^-1
// (Cm (b_r - b0)), W_obs = (Cm b0)' S^-1 (Cm b0), p = add-one share of W_r >= W_obs, a W_r
// within the tie tolerance of W_obs (wooldid_tietol) counting as reaching it
void wooldid_bootqf(string scalar accname, string scalar obsbname, string scalar colslist,
                    string scalar Cname, string scalar outp, string scalar outn,
                    string scalar outwobs, string scalar outW)
{
  real matrix A, D, Cm, R, Si, dev
  real rowvector idx, b0, sc, ev
  real colvector ok, Wr, d
  real scalar n, r, Wobs, nex
  st_local(outp, ".")
  st_local(outn, "0")
  st_local(outwobs, ".")
  idx = strtoreal(tokens(colslist))
  A = st_matrix(accname)[., idx']
  b0 = st_matrix(obsbname)[1, idx']
  Cm = st_matrix(Cname)
  Wr = J(rows(A), 1, .)
  st_matrix(outW, Wr)
  if (hasmissing(b0)) return
  ok = rowmissing(A) :== 0
  n = sum(ok)
  st_local(outn, strofreal(n))
  if (n < 2) return
  D = select(A, ok)
  dev = D :- mean(D)
  R = Cm * ((dev' * dev) / (n - 1)) * Cm'
  R = (R + R')/2
  sc = sqrt(diagonal(R))'
  if (min(sc) <= 0 | missing(sc)) return
  R = R :/ (sc' * sc)
  ev = symeigenvalues(R)
  if (min(ev) < -1e-8*max(abs(ev)) | max(ev) <= 0 | min(ev) < 1e-8*max(ev)) return
  Si = invsym(R) :/ (sc' * sc)
  d = Cm * b0'
  Wobs = d' * Si * d
  if (Wobs < 0 | Wobs >= .) return
  for (r = 1; r <= rows(A); r++) {
    if (!ok[r]) continue
    d = Cm * (A[r, .] - b0)'
    Wr[r] = d' * Si * d
  }
  st_matrix(outW, Wr)
  // a W_r within the tie tolerance of W_obs counts as reaching it (wooldid_tietol)
  nex = sum(select(Wr, Wr :< .) :>= Wobs - wooldid_tietol(Wobs))
  st_local(outwobs, strofreal(Wobs, "%21x"))
  st_local(outp, strofreal((1 + nex)/(n + 1), "%21x"))
}

// cell tables (the e(cfx*) matrices): per row, the cell's draws ranked against the
// comparator cell (cmp: the observed run's cells, 1 row, same keys), the interval about the
// displayed cell estimate; studentized under ritstat by the replication and comparator
// cell standard errors. Column secol is left as the worker posted it (analytic or blank),
// pcol/lbcol/ubcol are rewritten. Rows with no usable draws are blanked. Cells are not part of
// the all-or-nothing replication test, so a cell can rest on fewer draws than the completed
// replications (done): locals wdpcshort (the number of such cells) and wdpcmin (the fewest
// draws among them) report it
void wooldid_ricellwire(string scalar mname, string scalar accname, string scalar cmpname,
                          string scalar seaccname, string scalar cmpsename, real scalar obscol,
                          real scalar secol, real scalar pcol, real scalar lbcol, real scalar ubcol,
                          real scalar lvl, real scalar M, real scalar orow, real scalar absp,
                          real scalar done)
{
  real matrix Mx, A, S, C, CS
  string colvector mk
  string matrix cs
  real colvector s
  real rowvector row
  real scalar i, k, r, al, zc, b, sobs, ts, exk, memb, so, nshort, nmin
  transmorphic t
  Mx = st_matrix(mname)
  A = st_matrix(accname)
  C = st_matrix(cmpname)
  cs = st_matrixcolstripe(accname)
  ts = (seaccname != "")
  if (ts) {
    S = st_matrix(seaccname)
    CS = st_matrix(cmpsename)
  }
  t = asarray_create()
  for (k = 1; k <= rows(cs); k++) asarray(t, cs[k, 2], k)
  mk = wooldid_bootcellkey(mname, 0)
  al = (100 - lvl)/200
  zc = invnormal(1 - al)
  nshort = 0
  nmin = .
  for (i = 1; i <= rows(Mx); i++) {
    Mx[i, pcol] = .
    Mx[i, lbcol] = .
    Mx[i, ubcol] = .
    if (!asarray_contains(t, mk[i])) continue
    k = asarray(t, mk[i])
    b = Mx[i, obscol]
    if (b >= .) continue
    if (!ts) {
      s = A[., k]
      sobs = C[1, k]
      so = 1
    }
    else {
      s = J(rows(A), 1, .)
      for (r = 1; r <= rows(A); r++) {
        if (A[r, k] < . & S[r, k] < . & S[r, k] > 0) s[r] = A[r, k]/S[r, k]
      }
      so = CS[1, k]
      if (so >= . | so <= 0 | C[1, k] >= .) continue
      sobs = C[1, k]/so
    }
    // membership, not completeness (the cell accumulator carries one row per replication,
    // so orow indexes it directly)
    exk = (M < . & sum(s :< .) == M)
    memb = wooldid_rimemb(s, sobs, M, orow)
    row = wooldid_ritail(s, sobs, exk, memb, al, zc, absp, (M >= .))
    if (row[1] < done) {
      nshort++
      if (row[1] < nmin) nmin = row[1]
    }
    if (row[13] != 1) continue
    Mx[i, pcol] = row[3]
    if (row[10] == 1) continue
    Mx[i, lbcol] = b - row[5]*so
    Mx[i, ubcol] = b - row[4]*so
    if (M >= .) {
      Mx[i, lbcol] = wooldid_ritouch(Mx[i, lbcol], row[5], row[2])
      Mx[i, ubcol] = wooldid_ritouch(Mx[i, ubcol], row[4], row[2])
    }
  }
  st_matrix(mname, Mx)
  st_local("wdpcshort", strofreal(nshort))
  st_local("wdpcmin", strofreal(nmin))
}

// risave(): after wooldid_bootsavemk has laid out _rep and the coefficient (and se_*)
// columns, append the assignment block - one column per cluster, holding the onset that
// cluster carried in each replication (row 1: the observed onset). With stem "cohort_" the
// same block for the cohort codes (several untreated cohorts); the default stem is "onset_"
void wooldid_risaveasg(string scalar assignname, string scalar clusvals, string scalar obsons, | string scalar stem)
{
  real matrix Asg
  real rowvector cv, oo
  real scalar c, idx
  string scalar nm
  if (args() < 4) stem = "onset_"
  Asg = st_matrix(assignname)
  cv = strtoreal(tokens(clusvals))
  oo = strtoreal(tokens(obsons))
  // lists that do not conform to the assignment matrix write no assignment block at all. A
  // cluster whose strtoname()d column name is already taken - by a coefficient column laid
  // out by wooldid_bootsavemk, or by an earlier cluster whose id maps to the same string - is
  // skipped, so the file carries no column for it
  if (cols(cv) != rows(Asg) | cols(oo) != rows(Asg)) return
  for (c = 1; c <= rows(Asg); c++) {
    nm = strtoname(stem + strofreal(cv[c], "%20.0g"))
    if (_st_varindex(nm) < .) continue
    idx = st_addvar("double", nm)
    st_store(., idx, oo[c] \ Asg[c, .]')
  }
}


// rebuild i from a replication's drawn onsets. `map' is the L x 2 matrix of (observed onset
// level, the i code that cohort carries), a bijection verified in wooldid_rictl when the
// clusters lie inside cohorts; every row whose drawn onset is one of the levels takes THAT LEVEL'S
// OBSERVED i CODE, so the observed assignment reproduces the observed i exactly. Rows with
// no drawn onset - never-treated in this replication, or outside the design sample the
// cluster map covers - take ncode, one code for all of them because they are one
// never-treated group. A row whose user i (ivar) is missing takes a missing rebuilt i, so a
// replication drops exactly the rows the observed run dropped for a missing i. The lookup is
// one vectorized pass per map row, on exact double equality, which is safe because the drawn
// onsets ARE observed onset values moved between clusters, never recomputed; the map's
// levels are non-missing, so a missing onset matches none of them. With several untreated
// cohorts wooldid_rirun passes the drawn cohort code in place of the onset and a map of every
// code to itself, so each row takes the code its cluster drew; ncode is then the smallest
// untreated cohort's code. NOTE the `//' comment marker: a `*' inside a mata block is
// multiplication
void wooldid_riirb(string scalar repons, string scalar repi, string scalar map, real scalar ncode, string scalar ivar)
{
  real matrix M
  real colvector a, o, k
  real scalar j
  M = st_matrix(map)
  a = st_data(., repons)
  o = J(rows(a), 1, ncode)
  for (j = 1; j <= rows(M); j++) {
    k = selectindex(a :== M[j, 1])
    if (rows(k)) o[k] = J(rows(k), 1, M[j, 2])
  }
  k = selectindex(st_data(., ivar) :>= .)
  if (rows(k)) o[k] = J(rows(k), 1, .)
  st_store(., repi, o)
}

// the observed run's own standard errors by column (the e(V) diagonal; sentinel and
// non-positive entries stay missing, as in wooldid_bootgrab)
void wooldid_ricse(string scalar outname, real scalar K)
{
  real matrix V
  real rowvector out
  real scalar k, v
  out = J(1, K, .)
  V = st_matrix("e(V)")
  // positional indexing is admissible here and would not be in wooldid_bootgrab, whose
  // header is emphatic that the same harvest must be name-aligned: this reads the observed
  // run's e(V), whose rows are the observed e(b)'s columns, so no resample-shortened table
  // can reach this function. The guard below is therefore not a fallback: rows(V) != K
  // leaves cmpse entirely missing, wooldid_ristat then sets sobs = . for every column,
  // and the whole studentized randomization-inference surface returns live = 0 and blanks - silently,
  // rc 0, no caution. If it is ever reachable, that is a bug rather than a degradation
  if (rows(V) == K) {
    for (k = 1; k <= K; k++) {
      v = V[k, k]
      if (v > 0 & v < .) out[k] = sqrt(v)
    }
  }
  st_matrix(outname, out)
}

// the all-or-nothing replication test. Q = the columns the observed run estimated
// (excl == 0); under ritstat (seaccname != "") Q_se = the Q columns whose observed analytic
// se is usable (> 0 and non-missing). Sets local wdp_rowok to "1" when row r of the
// accumulator carries every Q column and, under ritstat, a usable se (> 0 and
// non-missing) for every Q_se column; otherwise to "0", and row r of the accumulator (and of
// the se accumulator) is written back all-missing, so a failed replication leaves nothing in
// any column. The accumulators are preallocated and striped, so the write-back uses
// st_replacematrix (see wooldid_bootgrab)
void wooldid_rirowq(string scalar accname, string scalar seaccname, real scalar r,
                      string scalar exclname, string scalar aseobsname)
{
  real matrix A, S
  real rowvector ex, ao
  real scalar k, ok, ts, qs
  A = st_matrix(accname)
  ex = st_matrix(exclname)
  ts = (seaccname != "")
  if (ts) {
    S = st_matrix(seaccname)
    ao = st_matrix(aseobsname)
  }
  ok = 1
  for (k = 1; k <= cols(A); k++) {
    if (ex[1, k] != 0) continue
    if (A[r, k] >= .) ok = 0
    if (ts) {
      qs = (ao[1, k] > 0 & ao[1, k] < .)
      if (qs & !(S[r, k] > 0 & S[r, k] < .)) ok = 0
    }
  }
  if (!ok) {
    A[r, .] = J(1, cols(A), .)
    st_replacematrix(accname, A)
    if (ts) {
      S[r, .] = J(1, cols(S), .)
      st_replacematrix(seaccname, S)
    }
  }
  st_local("wdp_rowok", (ok ? "1" : "0"))
}

// the relative period a horizon label names. The event-study
// labels are pre#/post#. Anything else - including the "it_post0" tail a shorter family
// prefix picks up from a longer family's row name - returns missing, which is what makes
// the prefix-plus-parse column scan below self-disambiguating
real scalar wooldid_esrelx(string scalar s)
{
  if (substr(s, 1, 4) == "post") return(strtoreal(substr(s, 5, .)))
  if (substr(s, 1, 3) == "pre") return(-strtoreal(substr(s, 4, .)))
  return(.)
}

// the SIMULTANEOUS (sup-t / uniform) band for one event-study family, simulated
// from the family's own analytic covariance. The pointwise intervals in the table cover
// each horizon with probability level(); a simultaneous band covers EVERY horizon of the
// family at once with that probability, which is what a reader who scans a whole event
// study for "the effect is zero everywhere before onset" actually needs.
// Construction: studentize the family's covariance to a correlation matrix R, draw
// z ~ N(0, R), and take c = the level() quantile of max_h |z_h| (Montiel Olea and
// Plagborg-Moller 2019). With a finite df - the regression's residual df, which the
// pointwise margins intervals use - each draw's max_h |z_h| is divided by one common
// sqrt(chi2_df/df), so c is the sup quantile of a multivariate t with df; with df missing the
// law is normal. The band is b_h +/- c*se_h, the pointwise interval scaled by one common
// factor c/t_{df,level} (c/z_{level} under the normal law). c is the simulated quantile itself,
// with no floor at the pointwise quantile: the sup over two or more horizons is at least that
// quantile in the population, but at nd draws the simulated c can land below it when the
// horizons are almost perfectly correlated, and the band is then shown narrower than the
// pointwise interval. R is eigen-decomposed with the
// eigenvalues floored at zero rather than factored by cholesky, because a rank-deficient
// family - a structurally collinear horizon set - is ordinary here, and cholesky would
// simply fail on it.
// The factor applied to the draws is the SYMMETRIC root U*diag(sqrt(lam))*U', not
// U*diag(sqrt(lam)). Both give z ~ N(0, R), but the second depends on which eigenvectors
// the decomposition happens to return: a sign, or a rotation inside a repeated or null
// eigenvalue, can flip with the last bit of R, and each flip maps the same normal draws to a
// different sample, which moved c in its third digit between two runs of one model (default
// against nofastcollapse, one Stata-MP processor against eight). The symmetric root is a
// function of R alone. Eigenvalues below 1e-12 of the largest are rounding residue of a
// null direction and are set to zero, so that residue cannot enter
// the draws either.
// Horizons with a non-positive or missing variance are dropped from the family before
// the draw: they have no pointwise interval either.
// WHICH COVARIANCE, and why no check: the half-width is c*sqrt(e(V_es_*)[j,j]), while the
// pointwise interval this band is drawn over comes from e(V)/r(table). Those are the same
// quantity computed twice and agree to about 1e-16 only on the ordinary analytic path -
// wooldid_vspl records the measurement and gates every splice on a 1e-8 relative diagonal
// check for exactly that reason. This kernel applies no such gate, and needs none only
// because every divergent path also WITHHOLDS e(V_es_*): the event-study capture that creates it is
// gated on impvalues being empty and on marginsdof not being nose, and e(V_es_ame*) is
// withheld under AMESE containment. The cost if that invariant ever breaks: on
// the bootstrap side the band came out NARROWER than the pointwise interval beside it.
// RNG: this kernel draws with rnormal(), and with a finite df then rchi2(), on the CALLER's
// stream. Reproducibility is entirely
// wooldid_esband's doing (it saves c(rngstate), sets a seed for each family from rseed() or
// a fixed internal seed and the family's name, and restores), so a family's critical value
// does not depend on which other families the run bands. The nd >= 100 floor below is a defensive guard on
// a parameter no user sets.
real scalar wooldid_esbanda(string scalar vn, string scalar bn, real scalar lev,
                            real scalar nd, string scalar outn, string scalar critl,
                            real scalar df)
{
  real matrix V0, V, U, L, Z, out
  real rowvector b0, lam
  string matrix cs, ocs
  real colvector sel, sd, M
  real scalar k, m, j, r, c, tol
  V0 = st_matrix(vn)
  b0 = st_matrix(bn)
  cs = st_matrixcolstripe(vn)
  k = rows(V0)
  if (k < 2 | cols(V0) != k | cols(b0) != k | nd < 100) return(0)
  sel = J(0, 1, .)
  for (j = 1; j <= k; j++) {
    if (V0[j, j] > 0 & V0[j, j] < . & b0[j] < . & wooldid_esrelx(cs[j, 2]) < .) sel = sel \ j
  }
  m = rows(sel)
  if (m < 2) return(0)
  V = J(m, m, 0)
  for (j = 1; j <= m; j++) for (r = 1; r <= m; r++) V[j, r] = V0[sel[j], sel[r]]
  sd = J(m, 1, .)
  for (j = 1; j <= m; j++) sd[j] = sqrt(V[j, j])
  for (j = 1; j <= m; j++) for (r = 1; r <= m; r++) V[j, r] = V[j, r]/(sd[j]*sd[r])
  V = (V + V')/2
  U = .
  lam = .
  symeigensystem(V, U, lam)
  tol = max(lam)*1e-12
  for (j = 1; j <= m; j++) if (lam[j] < tol | lam[j] >= .) lam[j] = 0
  L = U * diag(sqrt(lam)) * U'
  Z = L * rnormal(m, nd, 0, 1)
  M = J(nd, 1, .)
  for (r = 1; r <= nd; r++) M[r] = max(abs(Z[., r]))
  if (df > 0 & df < .) M = M :/ sqrt(rchi2(nd, 1, df) :/ df)
  M = sort(M, 1)
  c = wooldid_bootqs(M, lev/100)
  if (c >= . | c <= 0) return(0)
  out = J(3, m, .)
  ocs = J(m, 2, "")
  for (j = 1; j <= m; j++) {
    out[1, j] = b0[sel[j]] - c*sd[j]
    out[2, j] = b0[sel[j]] + c*sd[j]
    out[3, j] = wooldid_esrelx(cs[sel[j], 2])
    ocs[j, 2] = cs[sel[j], 2]
  }
  st_matrix(outn, out)
  st_matrixrowstripe(outn, (J(3, 1, ""), ("lb", "ub", "relyr")'))
  st_matrixcolstripe(outn, ocs)
  st_local(critl, strofreal(c, "%21x"))
  return(m)
}

// the same band from the BOOTSTRAP replications - one pass over the accumulator
// of coefficient draws, and no distributional assumption. For each
// listwise-complete replication take M_r = max_h |b_rh - b_obs_h| / sd_h, with sd_h the
// standard deviation of that horizon's draws over the same rows; c is the level() quantile of the M_r under
// wooldid_bootci's order-statistic rule, and the band is b_obs_h +/- c*sd_h.
// LISTWISE is load-bearing: the maximum is a property of a whole replication, so a row
// missing one horizon cannot contribute a maximum over all of them. The sd is computed
// on the same rows, so the band's own scale and its critical value come from one sample -
// which is why sd_h can differ very slightly from the table's per-column standard error
// when some replications failed.
// The family's columns are found by scanning the observed coefficient names for the
// family prefix and keeping those whose remainder parses as a relative period.
// DEGENERATE-HORIZON POLICY. A structural-zero horizon of a dose (ame) family - observed
// coefficient exactly 0 and every draw that is not missing exactly 0, because every
// dose-slope term it sums was dropped in the observed fit and in each replication - is left
// out of the family before anything else, and the other horizons are banded, as
// wooldid_esbanda leaves out a horizon with no variance. Any other bad horizon still
// REFUSES THE WHOLE FAMILY (each `return(0)' below: a missing observed coefficient, a zero or
// missing draw SD), unlike esbanda, which drops any horizon with non-positive or missing
// variance: the critical value is a maximum over the family's horizons taken replication by
// replication, so a horizon that cannot supply a denominator at every retained replication
// changes what the maximum is over.
// LOCALS THAT CHANGE MEANING in the body below: `mx' is a row-completeness FLAG in the selection
// loop and a running max in the band loop; `d' is a parsed relative year in the column
// scan, then a running sum of squares in the SD loop, then a standardized deviation in the
// band loop.
real scalar wooldid_bootband(string scalar accn, string scalar obsn, string scalar px,
                             real scalar lev, string scalar outn, string scalar critl,
                             string scalar nl, string scalar whyl)
{
  real matrix A, O, out
  string matrix cs, ocs
  real colvector sel, rel, idx, sd, M, p, szk
  real scalar K, R, m, j, r, n, c, d, mx, mu, lp, szn, szd, sz0
  A = st_matrix(accn)
  O = st_matrix(obsn)
  cs = st_matrixcolstripe(obsn)
  K = cols(O)
  R = rows(A)
  if (cols(A) != K | R < 2) return(0)
  // every refusal below says why, naming the horizon that caused it, so the caller's caution can
  // name it too. An empty reason means "this family is not present here" (fewer than two
  // horizons carry the prefix, or there are no replications) rather than "this family was
  // refused" - which is what lets the caller tell a genuinely absent family apart from one it
  // declined to band.
  st_local(whyl, "")
  lp = strlen(px)
  sel = J(0, 1, .)
  rel = J(0, 1, .)
  for (j = 1; j <= K; j++) {
    if (substr(cs[j, 2], 1, lp) != px) continue
    d = wooldid_esrelx(substr(cs[j, 2], lp + 1, .))
    if (d >= .) continue
    sel = sel \ j
    rel = rel \ d
  }
  m = rows(sel)
  if (m < 2) return(0)
  // structural-zero horizons of a dose family are set aside (see the policy note above);
  // the family is named as unbanded when fewer than two horizons are left
  if (substr(px, 1, 6) == "ES_ame") {
    szk = J(m, 1, 1)
    for (j = 1; j <= m; j++) {
      if (O[1, sel[j]] != 0) continue
      szd = 0
      sz0 = 1
      for (r = 1; r <= R; r++) {
        if (A[r, sel[j]] >= .) continue
        szd++
        if (A[r, sel[j]] != 0) sz0 = 0
      }
      if (szd > 0 & sz0) szk[j] = 0
    }
    szn = m - sum(szk)
    if (szn > 0) {
      sel = select(sel, szk)
      rel = select(rel, szk)
      m = rows(sel)
      if (m < 2) {
        st_local(whyl, "fewer than two horizons of the family are left once its " +
                       "structural-zero horizons are set aside")
        return(0)
      }
    }
  }
  p = order(rel, 1)
  sel = sel[p]
  rel = rel[p]
  idx = J(0, 1, .)
  for (r = 1; r <= R; r++) {
    mx = 1
    for (j = 1; j <= m; j++) {
      if (A[r, sel[j]] >= .) mx = 0
    }
    if (mx) idx = idx \ r
  }
  n = rows(idx)
  if (n < 2) {
    st_local(whyl, "fewer than two replications are complete over every horizon of the family")
    return(0)
  }
  sd = J(m, 1, .)
  for (j = 1; j <= m; j++) {
    if (O[1, sel[j]] >= .) {
      st_local(whyl, "the observed coefficient at horizon " +
                     substr(cs[sel[j], 2], lp + 1, .) + " is missing")
      return(0)
    }
    mu = 0
    for (r = 1; r <= n; r++) mu = mu + A[idx[r], sel[j]]
    mu = mu/n
    d = 0
    for (r = 1; r <= n; r++) d = d + (A[idx[r], sel[j]] - mu)^2
    sd[j] = sqrt(d/(n - 1))
    if (sd[j] <= 0 | sd[j] >= .) {
      st_local(whyl, "the bootstrap standard deviation at horizon " +
                     substr(cs[sel[j], 2], lp + 1, .) + " is zero or missing")
      return(0)
    }
  }
  M = J(n, 1, .)
  for (r = 1; r <= n; r++) {
    mx = 0
    for (j = 1; j <= m; j++) {
      d = abs(A[idx[r], sel[j]] - O[1, sel[j]])/sd[j]
      if (d > mx) mx = d
    }
    M[r] = mx
  }
  M = sort(M, 1)
  c = wooldid_bootqs(M, lev/100)
  if (c >= . | c <= 0) {
    st_local(whyl, "the simultaneous critical value could not be formed from the draws")
    return(0)
  }
  out = J(3, m, .)
  ocs = J(m, 2, "")
  for (j = 1; j <= m; j++) {
    out[1, j] = O[1, sel[j]] - c*sd[j]
    out[2, j] = O[1, sel[j]] + c*sd[j]
    out[3, j] = rel[j]
    ocs[j, 2] = substr(cs[sel[j], 2], lp + 1, .)
  }
  st_matrix(outn, out)
  st_matrixrowstripe(outn, (J(3, 1, ""), ("lb", "ub", "relyr")'))
  st_matrixcolstripe(outn, ocs)
  st_local(critl, strofreal(c, "%21x"))
  st_local(nl, strofreal(n))
  return(m)
}

// splice ONE event-study
// family's covariance block into the posted e(V). vn is the working copy of e(V) (a
// Stata tempname, replaced in place so its stripes survive), en the family's e(V_es_*),
// px the e(V) row-name prefix for the family ("ES_att_", "ES_ame_it_SG2_", ...).
// Returns the number of off-diagonal PAIRS written, or 0 when the family was skipped.
//
// The whole safety argument is the per-family gate below. Every horizon that carries a
// positive-finite variance in e(V) must (a) match a row by name and (b) agree with the
// V_es diagonal to 1e-8 relative. The two are the same quantity computed twice - e(V)
// squares the standard error column of margins' r(table), V_es is r(V) itself - so on
// the ordinary analytic path they agree to about 1e-16 (measured), and ANY path where
// the reported scale is not the margins scale, or the variance is not the margins
// variance, fails the check and the family is left alone. That single test is what keeps
// impvalues (per-cluster t-test standard errors), the AMESE-scrubbed rows, a rescaled
// reporting scale and any future divergence out, without naming any of them.
// Rows whose e(V) diagonal is NOT positive-finite - a structural zero, or the -1e100
// sentinel the partial-identification rescue writes - keep a zero row and column: their
// diagonal is left exactly as posted, so a standard error that displays as missing today
// still does. (Zeroing the whole row and column would guard against `ereturn post'
// zeroing a nonsymmetric or highly singular VCE wholesale. That hazard does not arise
// here - the splice reaches e(V) through `ereturn repost', which accepts an indefinite
// matrix and a -1e100 diagonal verbatim (measured) - so only the off-diagonals are
// zeroed and the sentinel stands.)
real scalar wooldid_vspl(string scalar vn, string scalar en, string scalar px)
{
  real matrix V, E
  string matrix vs, es
  real colvector idx
  real scalar n, m, i, j, a, b, nsp
  string scalar want
  V = st_matrix(vn)
  E = st_matrix(en)
  if (rows(V) < 2 | rows(E) < 2) return(0)
  vs = st_matrixcolstripe(vn)
  es = st_matrixcolstripe(en)
  n = rows(vs)
  m = rows(es)
  if (rows(E) != m | cols(E) != m) return(0)
  idx = J(m, 1, 0)
  for (j = 1; j <= m; j++) {
    want = px + es[j, 2]
    for (i = 1; i <= n; i++) {
      if (vs[i, 2] == want) idx[j] = i
    }
  }
  for (j = 1; j <= m; j++) {
    if (idx[j] == 0) {
      // a horizon that HAS a variance but no row is a naming mismatch, not a dropped
      // row: refuse the family rather than splice part of it
      if (E[j, j] > 0 & E[j, j] < .) return(0)
      continue
    }
    a = idx[j]
    if (V[a, a] > 0 & V[a, a] < .) {
      if (E[j, j] <= 0 | E[j, j] >= .) return(0)
      if (abs(V[a, a] - E[j, j]) > 1e-8*abs(E[j, j])) return(0)
    }
  }
  nsp = 0
  for (j = 1; j <= m; j++) {
    if (idx[j] == 0) continue
    a = idx[j]
    if (V[a, a] <= 0 | V[a, a] >= .) continue
    for (i = j + 1; i <= m; i++) {
      if (idx[i] == 0) continue
      b = idx[i]
      if (V[b, b] <= 0 | V[b, b] >= .) continue
      if (E[j, i] >= .) continue
      V[a, b] = E[j, i]
      V[b, a] = E[j, i]
      nsp++
    }
  }
  if (nsp == 0) return(0)
  st_replacematrix(vn, V)
  return(nsp)
}

// One pass over the estimation frame marking each row with
// whether ITS OWN treated cell carries a live dose slope in e(b). L is the cell lattice built
// from the colnames: L[i_level, t_level] is 1 where that cohort-by-horizon interaction survived
// estimation. A row with zero or missing estimand weight contributes nothing to the margin, so
// it is left at 0 rather than being allowed to vouch for its cell. Rows whose levels fall
// outside L are rows for cells that produced no coefficient at all, which is the dead case.
void wooldid_sg1live(string scalar Lname, string scalar ivar, string scalar tvar,
                     string scalar wvar, string scalar touse, string scalar outvar)
{
  real matrix L, D
  real colvector o
  real scalar n, k, ii, tt
  L = st_matrix(Lname)
  D = st_data(., (ivar, tvar, wvar), touse)
  n = rows(D)
  o = J(n, 1, 0)
  for (k = 1; k <= n; k++) {
    if (D[k,3] == 0 | D[k,3] >= .) continue
    ii = D[k,1]
    tt = D[k,2]
    if (ii >= 1 & ii <= rows(L) & tt >= 1 & tt <= cols(L)) o[k] = L[ii, tt]
  }
  st_store(., outvar, touse, o)
}

end

* whether a stored command line carries a weight clause (1) or not (0). wooldid posts no weight
* type of its own, so wooldid_display reads e(cmdline). The clause is a bracket outside quotes
* and parentheses, before the options' comma, that opens with a word and an equals sign:
* [aw=w], [pweight = w], [weight=w]. Quoted and parenthesized text is skipped, so an if()
* expression's strings and function arguments cannot pass for one, and an explicit subscript
* (x[_n-1]) does not open with a word and an equals sign
cap mata: mata drop wooldid_wtcl()
mata:
real scalar wooldid_wtcl(string scalar s)
{
  real scalar k, n, d, q
  string scalar c, t
  n = strlen(s)
  d = 0
  q = 0
  t = ""
  for (k = 1; k <= n; k++) {
    c = substr(s, k, 1)
    if (c == char(34)) {
      q = !q
      continue
    }
    if (q) continue
    if (c == "(") d++
    else if (c == ")") d--
    else if (c == "," & d <= 0) break
    if (d == 0) t = t + c
  }
  return(ustrregexm(t, "\[\s*[A-Za-z]+\s*="))
}
end

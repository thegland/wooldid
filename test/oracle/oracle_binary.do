* oracle_binary.do - binary-treatment estimands against a hand-built oracle (oracle_lib.do: orc).
*
* What it checks: on ordinary designs (150 units, or 60 where i is the unit; 8 periods, three onset waves plus never-treated,
* cohort- and exposure-varying effects), every main, pretreatment and event-study row of
* att / att_it / att_i / att_itime - point estimate AND standard error - equals the oracle's, and
* the estimation N equals the oracle's own sample-formation rule. The oracle contains no wooldid code.
*
* Grid: {balanced, 10% of rows missing} x {i = onset cohort + fe(unit), i = unit} x weights x
* {pooled reference, fixed reference}; then event studies: pooled esprelength(2|3|5) and
* esfixedbaseperiod with esrelativeto(-1|-2). cluster(unit) throughout.
*
* Run from test/oracle/:  "<stata>" -e do oracle_binary.do    -> expect ORACLE_BINARY_ALL_PASS
clear all
set more off
set varabbrev off
set maxvar 20000
do "../../wooldidinstall/wooldid.ado"
do "oracle_lib.do"
local TOL 1e-9
local fails 0
local ncase 0
timer clear
timer on 1

* ---- main rows, all four estimands
foreach at in 0 .1 {
  foreach geo in coarse unit {
    foreach wt in none awr pwu {
      foreach mode in pooled esf {
        mk, attrit(`at') seed(77) units(`=cond("`geo'"=="unit", 60, 150)')
        local iv = cond("`geo'"=="coarse","coh","id")
        local fe = cond("`geo'"=="coarse","fe(id)","")
        local ww
        if "`wt'"=="awr" local ww [aw=wr]
        if "`wt'"=="pwu" local ww [pw=w]
        local es = cond("`mode'"=="esf","esf","")
        local ++ncase
        local tag main at`at' `geo' `wt' `mode'
        cap qui orc `iv' `ww', `fe' `es'
        local rco = _rc
        cap qui wooldid y `iv' t ttre `ww', att att_it att_i att_itime cluster(id) `fe' `es' regtol(12)
        local rcw = _rc
        if `rco' | `rcw' {
            dis as error "FAIL `tag': rc oracle `rco', wooldid `rcw'"
            local ++fails
            continue
        }
        oracle_cmp, tag(`tag')
        if !(r(maxb) < `TOL' & r(maxse) < `TOL' & r(dN) == 0 & r(nrow) >= 4) {
            dis as error "FAIL `tag'"
            local ++fails
        }
      }
    }
  }
}

* ---- event studies
foreach at in 0 .1 {
  foreach geo in coarse unit {
    foreach wt in none awr {
      foreach spec in "p 2" "p 3" "p 5" "e -1" "e -2" {
        mk, attrit(`at') seed(78) units(`=cond("`geo'"=="unit", 60, 150)')
        local iv = cond("`geo'"=="coarse","coh","id")
        local fe = cond("`geo'"=="coarse","fe(id)","")
        local ww
        if "`wt'"=="awr" local ww [aw=wr]
        local m : word 1 of `spec'
        local v : word 2 of `spec'
        if "`m'"=="p" {
            local oo pre(`v')
            local wo espre(`v') espost(6)
        }
        else {
            local oo esf rel(`v')
            local wo esf esrelativeto(`v') espre(6) espost(6)
        }
        local ++ncase
        local tag es at`at' `geo' `wt' `spec'
        cap qui orc `iv' `ww', `fe' `oo'
        local rco = _rc
        cap qui wooldid y `iv' t ttre `ww', att att_it att_i att_itime cluster(id) `fe' `wo' regtol(12)
        local rcw = _rc
        if `rco' | `rcw' {
            dis as error "FAIL `tag': rc oracle `rco', wooldid `rcw'"
            local ++fails
            continue
        }
        oracle_cmp, tag(`tag')
        if !(r(maxb) < `TOL' & r(maxse) < `TOL' & r(dN) == 0 & r(nes) >= 4) {
            dis as error "FAIL `tag'"
            local ++fails
        }
      }
    }
  }
}
timer off 1
qui timer list
dis "ORACLE_BINARY cases=`ncase' seconds=" %5.0f r(t1)
if `fails' == 0 dis "ORACLE_BINARY_ALL_PASS"
else dis as error "ORACLE_BINARY_FAILS=`fails'"
exit, clear

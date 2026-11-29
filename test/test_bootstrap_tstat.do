* test_bootstrap_tstat.do - the bootstrap replicate rule and the iteffects cells.
* Run from test/: stata-mp -e do test_bootstrap_tstat.do
* T12b a replication that lacks some iteffects cells (a unit it did not draw) still counts:
* the cells are not in the replicate rule's required set. Prints BOOTTS_ALL_PASS iff all pass.
clear all
local REPO ..
do "`REPO'/wooldidinstall/wooldid.ado"
local fails 0

cap prog drop mkp
prog def mkp
  clear
  set obs 14
  gen unit = _n
  gen sg = mod(unit, 2)
  gen ttre = cond(unit<=5, 4, cond(unit<=10, 6, .))
  expand 8
  bysort unit: gen t = _n
  set seed 11
  gen y = 2*(t>=ttre & ttre<.) + 0.3*(t>=ttre & ttre<.)*sg + 0.1*unit + 0.05*t + rnormal()
end

local SPEC att att_it cluster(unit) esprelength(1) espostlength(1)

* ------------------------------------------ T12b: an iteffects cell never fails a replication
* The cells are keyed by unit, so a replication that does not draw a unit has no estimate for
* that unit's cells; such replications exist on this run (a w_<unit> resample column is 0 in
* some saved replication), and still none of the 40 failed
mkp
cap erase boot_ts_t12.dta
qui wooldid y unit t ttre, `SPEC' iteffects bootstrap(standard) reps(40) rseed(23) bootsave(boot_ts_t12)
local t12done = e(boot_completed)
local t12fail = e(boot_failed)
local t12und 0
cap confirm file boot_ts_t12.dta
if _rc == 0 {
  preserve
  use boot_ts_t12.dta, clear
  qui ds w_*
  foreach v in `r(varlist)' {
    qui count if _rep > 0 & `v' == 0
    if r(N) > 0 local ++t12und
  }
  restore
}
cap erase boot_ts_t12.dta
di "T12b failed=`t12fail' completed=`t12done' units left undrawn by some replication=`t12und'"
if `t12und' == 0 | `t12fail' != 0 | `t12done' != 40 {
  di as error "T12b FAIL: a replication lacking some iteffects cells must still count (want 0 failed of 40, with at least one unit undrawn somewhere)"
  local ++fails
}

if `fails' == 0 di as result "BOOTTS_ALL_PASS"
else di as error "BOOTTS_FAILS=`fails'"
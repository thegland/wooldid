# wooldid test suite

Everything here runs through `suite/run_full.sh` (see `suite/README.md`):

```bash
cd test/suite
./run_full.sh quick       # sync + oracle, about 2 minutes
./run_full.sh standard    # quick + cross-checks + battery, about 9 minutes: the per-change run
./run_full.sh all         # standard + the certification scripts, about 33 minutes
```

Every job runs on one Stata-MP processor (`suite/p1.do`), eight jobs at a time (`STATA_JOBS`).
The tests load the working tree's `wooldidinstall/wooldid.ado`.

## What is here, in the order it earns trust

1. **The oracle tier** (`oracle/`, eleven scripts): wooldid against estimates built by hand from
   `regress`, `reghdfe`, `ppmlhdfe`, `margins` and `lincom`, with no wooldid code on the reference
   side, on the recommended design (`i` = onset cohort, `fe(unit)`, `cluster(unit)`). Each script
   counts its comparisons and fails if fewer run than expected. These are the tests that can say a
   number is right.
   - `oracle_binary.do`, `oracle_contreat.do`, `oracle_linear_combos.do`: linear models (estimands,
     event studies, subgroups and their tests, weights, multi-way clustering, `timetrends`,
     unbalanced panels, continuous treatments).
   - `oracle_poisson_controls.do`, `oracle_poisson_estimands.do`, `oracle_poisson_contreat.do`,
     `oracle_poisson_tests.do`, `oracle_poisson_resampling.do`: the same under poisson, including
     the analytic event-study tests, the simultaneous band, `pretrendtest()`, both bootstraps and
     `randinf()`, with replications rebuilt by hand from the saved draws.
   - `oracle_ri_strata.do`, `oracle_ri_probs.do`, `oracle_ri_draws.do`: the randomization-inference
     engine (the assignment law, exact enumeration, replay of the draws, p-values, shift
     intervals).

   Two things to know when one of these fails: the poisson scripts absorb the fixed effects in the
   program's own order, because `ppmlhdfe`'s cluster covariance moves by about 1e-9 with that
   order; and one leg of `oracle_linear_combos.do` holds standard errors to 5e-7 because `margins`'
   rounding residue shows there at one processor.
2. **The external cross-checks** (`suite/newfeat/`, 13 scripts): randomization inference
   re-implemented outside wooldid, `ritest`, HonestDiD, the `pretrends` package, `jwdid`, `csdid`,
   `did_imputation`, `xtevent`, Stata's `bootstrap` prefix, a reghdfe common-onset oracle, and
   internal identities.
3. **The regression battery** (below): a bit-exact change detector over 84 configurations. It says
   a number moved, not that it was right.
4. **The certification scripts** (`test_*.do`, with `check_validate_sync.py`): return codes,
   message text and stored results. Most of their calls put `i` at the unit level with `cluster(i)`
   or no cluster at all, a design the help warns against. They track what the program does and
   says off the recommended path; they are not evidence about results on it.

## The regression battery

`runbattery.do` runs wooldid across a fixed set of configurations on frozen deterministic data and
dumps every e() scalar, macro and matrix cell in Stata's exact `%21x` hexadecimal format, with the
return code and the variable list after the run. Comparing two runs detects any change in
returned results, down to the last bit.

- `runbattery.do`: the 84 configurations. 55 run on the older fixtures (unit-level `i`), then the
  18 `rec_*` configurations on the recommended design, then three more on the older fixtures
  (`ri_basic_fn`, `ri_coarse`, `band_rseed`), then eight `rec_cc_*` configurations with a byX dose
  control on the recommended design.
- `data/`: the frozen input datasets, and `dta_rec.dta`, the recommended-design fixture (150 units
  in 30 states, 8 periods, onset waves at 4 and 6, half the units never treated).
- `mkdata.do`, `mkdata_rec.do`: regenerate `data/` (run from `test/`), apart from `dta_mixclus.dta`,
  a frozen simulated panel that `test_amescreen.do` reads. Changing a dataset invalidates
  `baseline/`.
- `compare.py`: compares two output directories (`python3 compare.py BASE NEW [--rtol 1e-9]`).
  It parses `%21x` and compares numerically with a relative tolerance and no absolute floor;
  missing values and strings compare exactly. A dump's `files|` line (the files a configuration
  saved) compares as a string. It tests itself on startup. `--rtol 0` is strict bit-exactness.
- `baseline/`: the reference outputs (Stata 19 MP, ONE processor, which
  `runbattery.do` sets). The battery is bit-reproducible at a fixed processor count. Between one
  processor and eight most configurations agree to 1e-12, and a few cells near zero and the
  simulated band critical value move more, so a comparison across processor counts needs a
  tolerance.
- `mkpathological.do`: builds `data/dta_path_*.dta`, pathological data shapes (no never-treated
  units, no controls, cohorts lacking pre- or post-periods, missing relative years, single
  observation cells, deeply imbalanced panels, poisson separation). A test on pathological data
  asks only whether the result is correct or the failure is visible (`suite/README.md`).

### Running it by hand

```bash
cd test && mkdir run_1 && cd run_1
"/Applications/Stata/StataMP.app/Contents/MacOS/stata-mp" -e do ../runbattery.do
python3 ../compare.py ../baseline . --rtol 0
```

(or `suite/run_full.sh battery`). For a change that should not alter results, expect 84
`IDENTICAL` lines and `TOTAL_DIFF_GROUPS=0`. One session takes about 8.5 minutes.

When a change is meant to move output, the differences must be exactly the ones predicted; then the
new outputs become the baseline (`cp run_1/<config>.csv baseline/`, committed with the change).
Copy only the configurations that were meant to move: `cp run_1/*.csv` re-blesses everything and
hides an unintended move.

When configurations are added, append them at the END of `runbattery.do`, so no earlier dump can
move. Require `IDENTICAL` for every existing configuration and `NEW config (no baseline)` for the
new names (`compare.py` exits 1 until they are blessed), run the battery a second time and compare
the new files run to run at `--rtol 0`, then copy only the new files into `baseline/` and commit
them with `runbattery.do`.

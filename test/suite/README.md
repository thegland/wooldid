# wooldid test suite: the runner

`run_full.sh` runs every test layer. `../README.md` describes the layers and the order of trust.

| tier | runs | time |
|---|---|---|
| `quick` | `sync` + `oracle` | about 2 minutes |
| `standard` | `quick` + `newfeat` + `battery` (the per-change run) | about 9 minutes |
| `all` (default) | `standard` + `cert` | about 33 minutes |

The first tier checks numbers against something independent of wooldid on the recommended design;
`cert` is the contract and off-design layer (return codes, message text, behaviour on designs the
help warns against). Times are for a 10-core machine with a pool of eight.

Every job runs on ONE Stata-MP processor (`p1.do`; `WOOLDID_SUITE_PROCS` overrides), eight jobs at
a time (`STATA_JOBS`). wooldid gains nothing from Stata-MP threads, and multi-threaded instances in
a pool oversubscribe the machine. The battery is one Stata session and runs alongside the other
components in one pool slot.

The runner exits nonzero if any component fails and appends every verdict to
`out/SUITE_REPORT.md`. Outputs land in `suite/out/` (ignored by git); `pool.log` records each job
as OK, TIMEOUT or INCOMPLETE with its duration.

## Usage

```bash
cd test/suite
./run_full.sh quick               # sync + oracle
./run_full.sh standard            # + newfeat + battery
./run_full.sh all                 # + the certification scripts
./run_full.sh cert newfeat        # components by name
STATA_JOBS=4 ./run_full.sh all    # a smaller pool
```

One script on its own, from `test/`: `stata-mp -e do suite/p1.do "$PWD/test_prerows.do"`. Stata
names the batch log after the last token of the command line.

## Components

| component | what it does | time |
|---|---|---|
| `sync` | `check_validate_sync.py`: the worker's and `wooldid_validate`'s syntax lines are byte-identical. `gen_messages_chapter.py --check`: chapter 14 of the guide is what the program's messages generate. No Stata | seconds |
| `oracle` | `test/oracle/*.do`: wooldid against hand-built `regress`/`reghdfe`/`ppmlhdfe` + `margins`/`lincom` references on the recommended design (`ORACLE_*_ALL_PASS` sentinels) | 1.5 min |
| `newfeat` | `suite/newfeat/*.do`: randomization inference re-implemented outside wooldid (exact, sampled, unequal counts, t statistics, probabilities), `ritest`, HonestDiD and its grid, the `pretrends` package, `jwdid`, `csdid`, `did_imputation`, `xtevent`, Stata's `bootstrap` prefix, a reghdfe common-onset oracle (event-study vector and covariance at machine precision), the fast-mode parity grid, feature identities | 6.5 min |
| `battery` | the bit-exact regression against `test/baseline` (`--rtol 0`; the 76 configurations of `test/runbattery.do` in one Stata session) | 8.5 min |
| `cert` | `test/test_*.do` and `check_validate_sync.py`. A script passes when its fresh log has a column-1 `*_ALL_PASS` line and no `*_FAILS=` line | 19 min pooled (the longest are `test_randinf3`, 16 min, and `test_refmargin`, 11.5 min) |
| `data` | rebuilds the datasets of `mkdata_suite.do` and `mkdata_admin.do` in `suite/data/` when one is absent; stops with a message if one of the eleven frozen wdbt fixtures is missing (below) | 3 min, skipped when present |

`newfeat` needs `honestdid`, `pretrends` and `jwdid` installed. `ritest`, `csdid`,
`did_imputation`, `xtevent` and `boottest` are optional: where one is absent, the legs that use it
are skipped and not counted, and the script still passes on its remaining legs.

## Which part to run

- Estimation, weights or margins code: `standard`, and the nearest `cert` scripts.
- Validation, screens or message text: the matching `cert` script, then `all`.
- A new feature: its `cert` script and `newfeat`.
- A new option: add a configuration to the battery.
- Before anything is published: `all`.

## The datasets in `suite/data/`

`mkdata_suite.do` builds the thirteen `dta_s_*` sets (each block sets its own seed, and a self-test
reloads every set and checks its properties) and `mkdata_admin.do` builds `dta_s_admin`, a
realistic administrative-style panel; `./run_full.sh data` regenerates them when one is absent. The
eleven wdbt fixtures (`binary_*`, `continuous_*`, `survey_rcs`) are frozen: no generator for them
ships, so keep the committed files.

## Role of pathological data

Some datasets are built so that a trustworthy answer is impossible (no controls, no never-treated
units, single-observation cells, separation, sentinel codings, knife-edge estimability): most of
the `test/data/dta_path_*.dta` shapes of `../mkpathological.do`, and `dta_s_imdegen` and
`dta_s_mintsent` in `suite/data/`. A test on such data answers one question: does wooldid give
correct results or fail visibly? It is not evidence that a feature works well; that evidence lives
on well-behaved data. Features should be tested on both kinds. When an error surfaces on
pathological data, try the same feature on well-behaved input before diagnosing.

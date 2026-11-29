#!/bin/bash
# wooldid comprehensive testing & assessment suite — orchestrator.
#
# Usage: ./run_full.sh [tier | component ...]
#   tiers:      quick     sync + oracle                                   about 1.5 minutes
#               standard  quick + newfeat + battery                       about 9 minutes; the per-change run
#               all       standard + cert                                 about 33 minutes (default)
#   In the tiers the battery (one Stata session, about 8.5 minutes) runs alongside the other
#   components in one pool slot.
#   components: data sync oracle newfeat battery cert
#   env: STATA_BIN (default: the standard macOS StataMP path)
#        STATA_JOBS (default 8)
#        WOOLDID_SUITE_PROCS (default 1): Stata-MP processors per job, set by p1.do. wooldid
#          gains nothing from Stata-MP threads, and multi-threaded instances in a pool
#          oversubscribe the machine: at 8 threads each, a loaded pool of 6 took an hour or more
#          for scripts that take 1 to 9 minutes on one processor.
#
# The main weight is on the recommended design (i = onset cohort, fe(unit), cluster(unit)) and
# on checks against something independent of wooldid: the oracle tier and the newfeat
# cross-checks. cert is the contract and off-design layer (return codes, message text,
# behaviour on designs the help warns against); it runs in `all`.
#
# Measured on a 10-core machine (pool 8, one processor per job): sync + oracle
# 1.5 min; newfeat 6.5 min; battery 8.5 min; standard 9 min; cert 19 min (50 scripts; the longest are test_randinf3 16 min and test_refmargin
# 11.5 min). See README.md.
#
# EXIT STATUS: nonzero if ANY component failed. The cumulative record is out/SUITE_REPORT.md.
set -u
SUITE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$SUITE/../.." && pwd)"
STATA_BIN="${STATA_BIN:-/Applications/Stata/StataMP.app/Contents/MacOS/stata-mp}"
STATA_JOBS="${STATA_JOBS:-8}"
OUT="$SUITE/out"
REPORT="$OUT/SUITE_REPORT.md"
mkdir -p "$OUT"
FAILRC=0

note() { echo "== $*" | tee -a "$REPORT"; }

# ---------- job pool with per-job timeout (macOS has no `timeout`) ----------
# Markers are created by the PARENT before spawning (no TOCTOU overshoot); stale
# markers from interrupted runs are swept at startup.
rm -f "$OUT"/.running.* 2>/dev/null
pool_wait_slot() {
  while [ "$(ls "$OUT"/.running.* 2>/dev/null | wc -l | tr -d ' ')" -ge "$STATA_JOBS" ]; do
    sleep 5
  done
}
run_stata_job() { # $1=workdir $2=dofile-abs $3=timeout-s $4=tag $5=sentinel-regex ('' = none) [$6.. = do-file arguments]
  local dir="$1" dofile="$2" tmo="$3" tag="$4" sentinel="$5"
  shift 5
  # Stata names the batch log after the LAST cmdline token with its extension replaced
  # by .log: the do-file when it takes no arguments, else the last argument (the newfeat
  # scripts and the data builders end in .../data, so their log is data.log).
  local logtok="$dofile"
  [ $# -gt 0 ] && logtok="${@: -1}"
  pool_wait_slot
  local marker="$OUT/.running.$tag"
  : > "$marker"
  (
    started=$(date +%s)
    timedout=0
    cd "$dir" || { echo "FAIL $tag (cd $dir)" >> "$OUT/pool.log"; rm -f "$marker"; exit 1; }
    # every job goes through p1.do, which sets the processor count (default 1) and then runs
    # the do-file; the batch log keeps its name (Stata names it after the last token)
    ( exec "$STATA_BIN" -e do "$SUITE/p1.do" "$dofile" "$@" ) >/dev/null 2>&1 &
    pid=$!
    while kill -0 "$pid" 2>/dev/null; do
      sleep 10
      if [ $(( $(date +%s) - started )) -gt "$tmo" ]; then
        kill "$pid" 2>/dev/null
        sleep 10
        kill -9 "$pid" 2>/dev/null
        echo "TIMEOUT $tag ($dofile after ${tmo}s)" >> "$OUT/pool.log"
        timedout=1
        break
      fi
    done
    wait "$pid" 2>/dev/null
    dur=$(( $(date +%s) - started ))
    log="$(basename "$logtok")"; log="${log%.*}.log"
    if [ "$timedout" -eq 1 ]; then
      :   # one problem line per job: TIMEOUT is already recorded, no INCOMPLETE on top
    elif [ -z "$sentinel" ] || grep -qE "$sentinel" "$log" 2>/dev/null; then
      echo "OK $tag (${dur}s)" >> "$OUT/pool.log"
    else
      echo "INCOMPLETE $tag (no /$sentinel/ in $log, ${dur}s)" >> "$OUT/pool.log"
    fi
    rm -f "$marker"
  ) &
}
# wait for the pooled jobs. A battery that battery_start left running alongside is not waited
# for (battery_finish does that): the other jobs are done when their markers are gone.
BTAG=""
pool_drain() {
  if [ -z "$BTAG" ] || [ ! -e "$OUT/.running.$BTAG" ]; then wait; return; fi
  while ls "$OUT"/.running.* 2>/dev/null | grep -qv "/\.running\.$BTAG\$"; do sleep 2; done
}

# grade a Stata log produced by a self-checking suite: the result line must START the
# line (batch echoes of source lines begin '. ' or '> ', so column-1 anchoring rejects
# them) and no column-1 FAILS line may exist. The log must be newer than $2.
suite_log_pass() { # $1=logfile $2=epoch-floor
  [ -f "$1" ] || return 1
  local mt
  mt=$(stat -f %m "$1" 2>/dev/null || echo 0)
  [ "$mt" -ge "$2" ] || return 1
  grep -qE '^[A-Z0-9_]+_ALL_PASS' "$1" || return 1
  grep -qE '^[A-Z0-9_]+_FAILS=' "$1" && return 1
  return 0
}

# ---------- components ----------
do_data() {
  # 25 = 13 mkdata_suite + 1 mkdata_admin + the 11 wdbt fixtures. The three
  # realistic fixtures (dta_s_stateyear, dta_s_biennial, dta_s_contcell) are inside the
  # mkdata_suite 13, self-tests included. The 11 wdbt fixtures (binary_*, continuous_*,
  # survey_rcs) are frozen and shipped in data/: this repository has no generator for
  # them, so a missing one stops this component before anything is built.
  # Raise the threshold WITH every new fixture: a stale threshold makes do_data skip
  # regeneration and every test on a new dataset dies r(601).
  local fx missing=""
  for fx in binary_balanced binary_mixed_imbalanced binary_fine binary_mixed_grain \
            continuous_control_compact continuous_within_compact continuous_control_dense \
            continuous_within_dense continuous_untreated_zero continuous_imbalanced_dense \
            survey_rcs; do
    [ -f "$SUITE/data/$fx.dta" ] || missing="$missing $fx.dta"
  done
  if [ -n "$missing" ]; then
    note "data: FAILED — frozen fixture(s) missing from $SUITE/data:$missing. They cannot be regenerated; restore them from the repository (git checkout -- $SUITE/data)"
    return 1
  fi
  if [ "$(ls "$SUITE/data"/*.dta 2>/dev/null | wc -l | tr -d ' ')" -ge 25 ]; then
    note "data: frozen datasets present — skipping regeneration"
    return 0
  fi
  note "data: building suite datasets into $SUITE/data"
  mkdir -p "$SUITE/data"
  local ok=0
  # Stata names the batch log after the LAST cmdline token, so both builders write
  # data.log (their argument is $SUITE/data), never mkdata_suite.log or mkdata_admin.log.
  # Each step runs in its own
  # subdirectory (both logs are kept), through the pool so it gets a
  # timeout, and is graded on its column-1 sentinel in that subdirectory's
  # data.log. Stata's shell exit status is 0 even when the do-file errors: the grep is
  # the gate. Steps stay sequential (the builders share $SUITE/data).
  local step sub dofile sentinel label
  for step in "suite|$SUITE/mkdata_suite.do|MKDATA_SUITE_SELFTEST_PASS|mkdata_suite" \
              "admin|$SUITE/mkdata_admin.do|MKDATA_ADMIN_SELFTEST_PASS|mkdata_admin"; do
    IFS='|' read -r sub dofile sentinel label <<< "$step"
    rm -rf "$OUT/datagen/$sub"; mkdir -p "$OUT/datagen/$sub"
    run_stata_job "$OUT/datagen/$sub" "$dofile" 1800 "data_$sub" "^$sentinel" "$SUITE/data"
    pool_drain
    if grep -q "^$sentinel" "$OUT/datagen/$sub/data.log" 2>/dev/null; then
      note "data: $label OK"
    else
      note "data: $label FAILED — see $OUT/datagen/$sub/data.log"; ok=1
    fi
  done
  return $ok
}

do_cert() {
  note "cert: working-tree certification suites (test/test_*.do + check_validate_sync.py)"
  : > "$OUT/cert.log"
  local floor
  floor=$(date +%s)
  for f in "$REPO"/test/test_*.do; do
    b=$(basename "$f" .do)
    rm -f "$REPO/test/$b.log"   # a stale log must never grade a failed launch as PASS
    run_stata_job "$REPO/test" "$f" 3600 "cert_$b" '^[A-Z0-9_]+_ALL_PASS'
  done
  pool_drain
  local ok=0
  for f in "$REPO"/test/test_*.do; do
    b=$(basename "$f" .do)
    if suite_log_pass "$REPO/test/$b.log" "$floor"; then
      echo "PASS $b" >> "$OUT/cert.log"
    else
      echo "FAIL $b (see $REPO/test/$b.log)" >> "$OUT/cert.log"
      ok=1
    fi
  done
  python3 "$REPO/test/check_validate_sync.py" >/dev/null 2>&1 \
    && echo "PASS check_validate_sync" >> "$OUT/cert.log" \
    || { echo "FAIL check_validate_sync" >> "$OUT/cert.log"; ok=1; }
  note "cert: $(grep -c '^PASS' "$OUT/cert.log")/$(wc -l < "$OUT/cert.log" | tr -d ' ') passing"
  grep '^FAIL' "$OUT/cert.log" | tee -a "$REPORT" || true
  return $ok
}

do_oracle() {
  note "oracle: hand-built oracles on ordinary designs (test/oracle/*.do; working tree)"
  : > "$OUT/oracle.log"
  local floor
  floor=$(date +%s)
  for f in "$REPO"/test/oracle/oracle_*.do; do
    b=$(basename "$f" .do)
    [ "$b" = "oracle_lib" ] && continue
    rm -f "$REPO/test/oracle/$b.log"
    run_stata_job "$REPO/test/oracle" "$f" 1800 "oracle_$b" '^[A-Z0-9_]+_ALL_PASS'
  done
  pool_drain
  local ok=0
  for f in "$REPO"/test/oracle/oracle_*.do; do
    b=$(basename "$f" .do)
    [ "$b" = "oracle_lib" ] && continue
    if suite_log_pass "$REPO/test/oracle/$b.log" "$floor"; then
      echo "PASS $b" >> "$OUT/oracle.log"
    else
      echo "FAIL $b (see $REPO/test/oracle/$b.log)" >> "$OUT/oracle.log"
      ok=1
    fi
  done
  note "oracle: $(grep -c '^PASS' "$OUT/oracle.log")/$(wc -l < "$OUT/oracle.log" | tr -d ' ') passing"
  grep '^FAIL' "$OUT/oracle.log" | tee -a "$REPORT" || true
  return $ok
}

do_sync() {
  note "sync: the worker's syntax line against wooldid_validate (check_validate_sync.py); the guide's messages chapter against the program (gen_messages_chapter.py)"
  local ok=0
  python3 "$REPO/test/check_validate_sync.py" >/dev/null 2>&1 \
    || { note "sync: FAIL - run python3 test/check_validate_sync.py"; ok=1; }
  python3 "$REPO/test/gen_messages_chapter.py" "$REPO/wooldidinstall/wooldid.ado" --check "$REPO/wooldidinstall/wooldid_agent_guide.md" >/dev/null 2>&1 \
    || { note "sync: FAIL - chapter 14 of the guide differs from the program (see test/gen_messages_chapter.py)"; ok=1; }
  [ $ok -eq 0 ] && note "sync: OK"
  return $ok
}

do_newfeat() {
  note "newfeat: cross-check components (working tree)"
  : > "$OUT/newfeat.log"
  local floor
  floor=$(date +%s)
  for f in "$SUITE"/newfeat/*.do; do
    [ -e "$f" ] || continue
    b=$(basename "$f" .do)
    rm -rf "$OUT/newfeat/$b"
    mkdir -p "$OUT/newfeat/$b"
    # through the pool so a hung script cannot hang the suite. The pool's own
    # sentinel check reads data.log (the last cmdline token); the grade below reads
    # every log in the directory.
    run_stata_job "$OUT/newfeat/$b" "$f" 1800 "nf_$b" '^[A-Z0-9_]+_ALL_PASS' \
      "$REPO/wooldidinstall/wooldid.ado" "$REPO/test/data"
  done
  pool_drain
  for f in "$SUITE"/newfeat/*.do; do
    [ -e "$f" ] || continue
    b=$(basename "$f" .do)
    pass=1
    for lg in "$OUT/newfeat/$b"/*.log; do
      [ -e "$lg" ] && suite_log_pass "$lg" "$floor" && pass=0
    done
    if [ $pass -eq 0 ]; then
      echo "PASS $b" >> "$OUT/newfeat.log"
    else
      echo "FAIL $b (see $OUT/newfeat/$b/)" >> "$OUT/newfeat.log"
    fi
  done
  local nfail
  nfail=$(grep -c '^FAIL' "$OUT/newfeat.log" 2>/dev/null || true)
  note "newfeat: $(grep -c '^PASS' "$OUT/newfeat.log" 2>/dev/null || echo 0) passing, $nfail failing"
  grep '^FAIL' "$OUT/newfeat.log" | tee -a "$REPORT" || true
  [ "$nfail" -eq 0 ]
}

# The battery is one Stata session of about eight minutes. battery_start puts it in a pool slot and
# returns; battery_finish waits for it and judges it. The tiers start it early so that it runs
# alongside the oracle tier and the cross-checks instead of after them; `battery` alone does both.
battery_start() {
  note "battery: working-tree bit-exact regression vs committed baseline (started)"
  rm -rf "$REPO/test/run_suitebatt"
  mkdir -p "$REPO/test/run_suitebatt"
  # through the pool for the timeout and the BATTERY_DONE sentinel (the battery has
  # no kill loop of its own, so a hung cell would hang the suite). pool.log is append-only
  # and never truncated, so a battery-only run would otherwise read the previous run's lines:
  # the tag carries this invocation's PID (pool.log lines are `STATUS tag (...)`).
  # runbattery.do resolves ../.. and ../data from the cwd, which the pool preserves.
  BTAG="battery_$$"
  run_stata_job "$REPO/test/run_suitebatt" "$REPO/test/runbattery.do" 3600 "$BTAG" '^BATTERY_DONE'
}
battery_finish() {
  wait
  local btag="$BTAG"
  BTAG=""
  if grep -qE "^(TIMEOUT|INCOMPLETE|FAIL) $btag " "$OUT/pool.log"; then
    note "battery: run did not complete — see $OUT/pool.log"
    return 1
  fi
  if python3 "$REPO/test/compare.py" "$REPO/test/baseline" "$REPO/test/run_suitebatt" --rtol 0 \
       > "$OUT/battery_compare.txt" 2>&1; then
    note "battery: IDENTICAL vs baseline"
    return 0
  fi
  note "battery: DIFFERENCES vs baseline — see $OUT/battery_compare.txt"
  return 1
}
do_battery() { battery_start; battery_finish; }

# ---------- main ----------
[ $# -eq 0 ] && set -- all
echo "# wooldid suite run $(date '+%Y-%m-%d %H:%M') (components: $*)" >> "$REPORT"
run_component() {
  "do_$1" || { FAILRC=1; note "COMPONENT FAILED: $1"; }
}
for c in "$@"; do
  case "$c" in
    data|cert|newfeat|battery|oracle|sync) run_component "$c" ;;
    # Tiers. The main weight sits on the recommended design and on independent checks:
    #   quick    - syntax sync + the oracle tier (hand-built regressions)            ~1.5 min
    #   standard - quick + external cross-checks (newfeat) + the regression battery  the per-change run
    #   all      - standard + the certification scripts (cert)
    quick) for cc in sync oracle; do run_component "$cc"; done ;;
    standard) for cc in data sync; do run_component "$cc"; done
              battery_start
              for cc in oracle newfeat; do run_component "$cc"; done
              battery_finish || { FAILRC=1; note "COMPONENT FAILED: battery"; } ;;
    all) for cc in data sync; do run_component "$cc"; done
         battery_start
         for cc in oracle newfeat cert; do run_component "$cc"; done
         battery_finish || { FAILRC=1; note "COMPONENT FAILED: battery"; } ;;
    *) echo "unknown component: $c"; exit 2 ;;
  esac
done
if [ $FAILRC -eq 0 ]; then
  note "run complete — ALL COMPONENTS PASS — report: $REPORT"
else
  note "run complete — FAILURES PRESENT — report: $REPORT"
fi
exit $FAILRC

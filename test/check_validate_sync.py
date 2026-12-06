#!/usr/bin/env python3
"""Guards for the wooldid_worker / wooldid_validate split. Run from anywhere:

    python3 test/check_validate_sync.py

Two checks, both static:

1. SYNTAX SYNC - the two programs re-parse the same `0', so their syntax lines
   must be BYTE-IDENTICAL. A drift (an option added to one but not the other)
   makes the validator reject every call using the new option - loud - or, if a
   type/default drifts, silently changes parsing.

2. C_LOCAL CLOSURE - every local ASSIGNED inside wooldid_validate must be either
   (a) in the blanket c_local return list, or (b) never read by the worker after
   the wooldid_validate call, or (c) assigned by the worker itself before its
   first read there. An edit that mutates one more local in the validator
   without adding it to the list would otherwise strand the worker on the stale
   syntax-parsed value with no error anywhere.
"""
import os
import re
import sys

ado = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..",
                   "wooldidinstall", "wooldid.ado")
src = open(ado, encoding="utf-8").read().split("\n")

fail = False

# ---- check 1: syntax lines byte-identical -----------------------------------
syn = [l for l in src if l.startswith("syntax [varlist(numeric default=none)]")]
if len(syn) != 2:
    print(f"FAIL: expected exactly 2 wooldid syntax lines, found {len(syn)}")
    fail = True
elif syn[0] != syn[1]:
    print("FAIL: the wooldid_worker and wooldid_validate syntax lines differ:")
    print("  a: " + syn[0][:120] + " ...")
    print("  b: " + syn[1][:120] + " ...")
    fail = True
else:
    print("OK: worker and validate syntax lines are byte-identical")

# ---- check 2: c_local closure ------------------------------------------------
# TWO PRECONDITIONS OF THIS CHECK, both properties of today's ado rather than of the
# checker, so they need re-verifying whenever the validator changes:
#  (1) span() ends a program at the FIRST line whose strip() is "end", so a nested end - a
#      mata: block, an inner program define - would silently truncate the body and shrink
#      the set of locals checked. (It resolves correctly today, including the worker's
#      INDENTED "  end", which only the .strip() makes findable.)
#  (2) the `assigned' scan below recognizes ONLY the `local' keyword, so a local created by
#      gettoken, by Mata's st_local(), or by c_local is invisible to the closure check. The
#      current wooldid_validate body contains none of those three; add one and this script
#      still prints "OK: c_local closure holds" while checking nothing about it.
def span(name):
    s = e = None
    for i, l in enumerate(src):
        if l.startswith(f"prog def {name}"):
            s = i
        elif s is not None and l.strip() == "end" and i > s:
            e = i
            break
    return s, e

ws, we = span("wooldid_worker")
vs, ve = span("wooldid_validate")
if None in (ws, we, vs, ve):
    print("FAIL: could not locate wooldid_worker / wooldid_validate program spans")
    sys.exit(1)
vbody = src[vs:ve]

clist = None
for l in vbody:
    if l.strip().startswith("foreach wdv_ret in"):
        clist = set(l.split(" in ", 1)[1].split(" {")[0].split())
if not clist:
    print("FAIL: could not find the c_local return list (foreach wdv_ret in ...)")
    sys.exit(1)

assigned = set()
for l in vbody:
    # mid-line mutations ("if COND local x ..." / "local ++x") are this file's dominant
    # idiom - a line-anchored match would miss them. skip
    # comment lines so prose after "* local ..." is not picked up.
    if l.lstrip().startswith("*"):
        continue
    m = re.search(r"(?:^|\s)(?:cap\s+)?local\s+(?:\+\+)?([A-Za-z_][A-Za-z0-9_]*)", l)
    if m:
        assigned.add(m.group(1))
assigned.discard("wdv_ret")

callidx = None
for i in range(ws, we):
    if "wooldid_validate `0'" in src[i]:
        callidx = i
        break
if callidx is None:
    print("FAIL: worker does not call wooldid_validate `0'")
    sys.exit(1)

worker_after = src[callidx + 1:we]
missing = []
for name in sorted(assigned - clist):
    first_read = first_assign = None
    pat_read = re.compile(r"`" + re.escape(name) + r"'")
    # THE NAME MUST BE THE THING BEING ASSIGNED, not merely present on the line. A pattern
    # like `^...(?:local|tempvar|tempname)\s.*\bNAME\b' would count a line that only READS
    # the local as assigning it - so an ordinary `local N = `nsg'' would register as an
    # assignment of nsg and suppress the finding, in the script whose whole job is to
    # catch that class. Two forms are recognized: `local NAME ...' (the macro is the
    # first token, optionally ++-prefixed) and `tempvar/tempname ... NAME ...' (any token
    # in the declaration list, but only a BARE one - a `NAME' dereference does not count,
    # so `tempvar `item'' is not an assignment of item.)
    # foreach/forvalues are recognized too, and have to be: the worker assigns `item'
    # fourteen times as a `foreach item in ...' loop variable. A loop
    # variable is a real assignment of the macro, so it belongs here; anything the worker
    # sets by some OTHER idiom (gettoken, mata st_local, c_local) is still invisible to this
    # check and would show up as a false positive here rather than passing silently.
    pat_assign = re.compile(
        r"^\s*(?:qui(?:etly)?\s+|cap(?:ture)?\s+|noi(?:sily)?\s+)*"
        r"(?:local\s+(?:\+\+)?" + re.escape(name) + r"(?![A-Za-z0-9_`])"
        r"|(?:tempvar|tempname)\s+(?:[A-Za-z_][A-Za-z0-9_]*\s+)*"
        + re.escape(name) + r"(?![A-Za-z0-9_`])"
        r"|(?:foreach|forv(?:al(?:ues)?)?)\s+" + re.escape(name) + r"(?![A-Za-z0-9_`]))"
    )
    for j, l in enumerate(worker_after):
        if first_read is None and pat_read.search(l):
            first_read = j
        if first_assign is None and pat_assign.match(l):
            first_assign = j
        if first_read is not None and first_assign is not None:
            break
    if first_read is not None and (first_assign is None or first_assign > first_read):
        missing.append(name)

# typo check: every c_local name must trace to the syntax line or an assignment
synline = syn[0].lower() if syn else ""
typos = [n for n in sorted(clist) if n not in assigned and n.lower() not in synline]

# BLANKET COVERAGE: every option the syntax line declares must appear in the c_local
# list. The blanket's own comment claims this is true "by construction", but nothing
# enforced it, and a new option that is merely LEFT OUT is invisible to the closure
# check above (the worker parses the syntax itself, so it reads a correct value - only
# the SHELL, which relies on the c_local, silently sees an empty one): the randinf() and
# bootstrap() replication option strings lose the option while every direct run behaves
# correctly.
opt_names = []
for tok in re.findall(r"[A-Za-z_]+", syn[0].split("]", 1)[-1] if syn else ""):
    opt_names.append(tok)
# recover each option's full name from the syntax line: NAMEabbrev(...) or NAMEabbrev
declared = set()
for m in re.finditer(r"(?<![A-Za-z_])([A-Za-z][A-Za-z_0-9]*)(?=\s*\(|\s|$)", syn[0] if syn else ""):
    declared.add(m.group(1).lower())
# syntax-line noise that is not an option
NOISE = {"syntax", "varlist", "numeric", "default", "none", "if", "aw", "fw", "pw", "string",
         "varname", "integer", "int", "numlist", "real", "name", "namelist", "passthru"}
uncovered = []
for opt in sorted(declared - NOISE):
    if opt in ("y", "i", "t"):
        continue
    if opt in {c.lower() for c in clist}:
        continue
    # options the blanket documents as deliberately excluded
    if opt in {"varlist", "weight", "exp"}:
        continue
    uncovered.append(opt)

if missing:
    print("FAIL: locals assigned in wooldid_validate, read by the worker after the "
          "call, but not in the c_local list: "
          + " ".join(missing))
    fail = True
else:
    print(f"OK: c_local closure holds ({len(assigned)} assigned, {len(clist)} returned)")
if typos:
    print("FAIL: c_local names that are neither syntax options nor assigned in the "
          "validator (typo?): " + " ".join(typos))
    fail = True
if uncovered:
    print("FAIL: syntax options not in the c_local blanket (the shell reads these as "
          "empty, so rep option strings and shell-side gates silently lose them): "
          + " ".join(uncovered))
    fail = True
else:
    print("OK: every syntax option is covered by the c_local blanket")

# ---- the randomization-inference draw-matrix cap, written four times ----
# The randomization-inference draw matrices are posted up to a cap of completed replications,
# Stata's matrix row limit c(max_matdim). That cap appears four times: the shell's e(ridist)
# test, wooldid_riwire's `done' test, the test on the caution the shell prints when it bites, and
# the limit the caution's text names (formatted from c(max_matdim) where it prints). They
# share no storage. If they drift, the run either announces a loss that did not happen, loses
# the matrices in silence, or names the wrong limit. This is not testable at run time without
# completing more replications than the limit, so it is pinned here instead. Of the caution's
# wording only the expression that supplies the number is read.
CAP = r"(\d+|c\(max_matdim\))"
# the caution may open with an SMCL paragraph directive ({p 0 4 2}): wooldid prints its messages
# as paragraphs that wrap between words
PARA = r"(?:\{p(?: [0-9]+)*\})?"
TEXTCAP = r"Stata's `=strtrim\(strofreal\((c\(max_matdim\)), \"%12\.0fc\"\)\)' row limit"
capvals = {}
joined = "\n".join(src)
# three of the four sit on two unique one-liners
for label, pat in [
    ("shell e(ridist) post", r"if\s+`wdp_r_done'\s*<=\s*" + CAP + r"\s+cap ereturn matrix ridist"),
    ("shell draw-matrix caution", r"if\s+`wdp_r_done'\s*>\s*" + CAP + r"\s+dis as text"),
]:
    hits = re.findall(pat, joined)
    if len(hits) != 1:
        print(f"FAIL: expected exactly one '{label}' site for the randomization-inference "
              f"draw-matrix cap, found {len(hits)}")
        fail = True
    else:
        capvals[label] = hits[0]
ptext_hits = re.findall(r"if\s+`wdp_r_done'\s*>\s*" + CAP + r"\s+dis as text \"" + PARA + r"Caution:[^\n]*?"
                        + TEXTCAP, joined)
if len(ptext_hits) != 1:
    print(f"FAIL: expected the randomization-inference draw-matrix caution's text to name the "
          f"row cap exactly once, found {len(ptext_hits)}")
    fail = True
else:
    capvals["caution text"] = ptext_hits[0][1]
# the last shares its shape with wooldid_bootwire's e(bootdist) twin, so it is identified by
# the matrices posted inside the block rather than by the test itself
riwire_hits = []
for idx, line in enumerate(src):
    m = re.search(r"if\s+`done'\s*<=\s*" + CAP + r"\s*\{", line)
    if m and any("ridist" in l for l in src[idx:idx + 14]):
        riwire_hits.append(m.group(1))
if len(riwire_hits) != 1:
    print(f"FAIL: expected exactly one wooldid_riwire draw-matrix cap site, found "
          f"{len(riwire_hits)}")
    fail = True
else:
    capvals["riwire draw-matrix post"] = riwire_hits[0]
if len(capvals) == 4:
    if len(set(capvals.values())) != 1:
        print("FAIL: the randomization-inference draw-matrix cap disagrees across its four sites: "
              + ", ".join(f"{k}={v}" for k, v in capvals.items()))
        fail = True
    else:
        print(f"OK: the randomization-inference draw-matrix cap is {next(iter(capvals.values()))} "
              f"at all four sites, the caution's text included")

# ---- the bootstrap draw-matrix cap and its caution ----
# wooldid_bootwire posts e(bootdist) only up to the same kind of cap, and the shell cautions
# when the matrix is withheld, keyed on the same completed-replication count
# (bootwire's `done' is the shell's `wdb_r_done'). The cap is written three times - bootwire's
# test, the shell caution's test and the row cap the caution's text names - and they share no
# storage, so they can drift. Pinned here for the randomization-inference twin's reason:
# exercising it needs more completed replications than the limit. The bootwire site is the
# `done' test with bootdist (not ridist) posted inside it. Of the caution's wording only the
# number in its text is read. Also pinned: the caution prints once, from the shell's bootstrap
# block below its part(boot) display - below the result tables - and before that block clears
# the replay marker.
bootwire_sites = []
for idx, line in enumerate(src):
    m = re.search(r"if\s+`done'\s*<=\s*" + CAP + r"\s*\{", line)
    if not m or any("ridist" in l for l in src[idx:idx + 20]):
        continue
    if any(re.search(r"ereturn matrix bootdist\s*=", l) for l in src[idx:idx + 20]):
        bootwire_sites.append((idx, m.group(1)))
bshell_sites = []
for idx, line in enumerate(src):
    m = re.match(r"\s*if\s+`wdb_r_done'\s*>\s*" + CAP + r"\s+dis as text \"" + PARA + r"Caution:.*?"
                 + TEXTCAP, line)
    if m:
        bshell_sites.append((idx, m.group(1), m.group(2)))
if len(bootwire_sites) != 1:
    print(f"FAIL: expected exactly one wooldid_bootwire draw-matrix cap site, found "
          f"{len(bootwire_sites)}")
    fail = True
elif len(bshell_sites) != 1:
    print(f"FAIL: expected the bootstrap draw-matrix caution exactly once, in the shell keyed on "
          f"`wdb_r_done' and naming the row cap in its text; found {len(bshell_sites)} "
          f"shell site(s)")
    fail = True
else:
    widx, bcap = bootwire_sites[0]
    sidx, scap, tcap = bshell_sites[0]
    # the nearest display call above the caution must be part(boot), with no marker clear between
    disp = None
    for j in range(sidx - 1, -1, -1):
        if re.match(r"\s*wooldid_display\s*,\s*part\(", src[j]):
            disp = j
            break
    cleared = disp is not None and any(re.match(r"\s*global WOOLDID_LASTRC\s*$", src[j])
                                       for j in range(disp, sidx))
    if disp is None or not re.match(r"\s*wooldid_display\s*,\s*part\(boot\)", src[disp]) or cleared:
        print("FAIL: the bootstrap draw-matrix caution does not print below the part(boot) display "
              "inside the shell's bootstrap block")
        fail = True
    elif len({bcap, scap, tcap}) != 1:
        print(f"FAIL: the bootstrap draw-matrix cap disagrees across its three sites: bootwire "
              f"test {bcap}, shell caution test {scap}, caution text {tcap}")
        fail = True
    else:
        print(f"OK: the bootstrap draw-matrix cap is {bcap} in the e(bootdist) test, "
              f"the shell caution's test and its text, and the caution "
              f"prints below part(boot)")

sys.exit(1 if fail else 0)

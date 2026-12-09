"""Public result names and messages for the current Stata interface."""

import re
import numpy as np


_OPTION_NAMES = {
    "pretrendpower": "pretrendtest", "gteffects": "iteffects",
    "bootdisplay": "bootcitype", "permute": "randinf",
    "permexact": "riexact", "permtstat": "ritstat", "permstrata": "ristrata",
    "permprobs": "riprobs", "permsave": "risave", "permabsp": "riabs",
    "permside": "riside", "permreps": "reps",
}
_RESULT_NAMES = {
    "gteffects": "iteffects", "gt_ncontained": "it_ncontained", "gt_ndegen": "it_ndegen",
    "boot_gteffects_family": "boot_iteffects_family",
    **{f"boot_{family}_gteffects": f"boot_{family}_iteffects" for family in ("pctl", "bc", "wald")},
}
_CALL = re.compile(r"\b([A-Za-z_]\w*)\(")
_RESULT_TABLE = re.compile(
    r"(?:wdidmainresults|wdidsgresults_\S+|pwsgs|iteffects|"
    r"ri_analytic_(?:mainresults|sgresults_\S+|pwsgs)|"
    r"boot_(?:wald|pctl|percentile|bc|bca|tpctl)_(?:mainresults|sgresults_\S+|pwsgs|iteffects))\Z"
)


def _flag_phrases(text):
    """Translate flags only in their fixed diagnostic phrases, never as data."""
    patterns = (
        r"\bgteffects(?= found no cohort-by-relative-period| is not available with )",
        r"(?<=with )gteffects(?=;)",
        r"\bgteffects(?= results show bc intervals| cells have no permutation distribution|/cfx cells carry)",
        r"\bpermexact(?= requires enumerating| is enumerating)",
        r"(?<=or )permexact(?=[,.])",
        r"(?<=not )permexact(?=\.)",
        r"(?<=consider )permexact(?=\.)",
        r"\bpermtstat(?=;| needs the plot cells' standard errors| inference cannot be)",
        r"(?<=and )permabsp(?= are alternative p-value conventions)",
    )
    for pattern in patterns:
        text = re.sub(pattern, lambda m: _OPTION_NAMES[m[0]], text)
    # This legacy branch can still report a current cohort-rebuilding failure.
    text = re.sub(r"^Error: permonsetcohorts requires ", "Error: randinf() requires ", text)
    text = re.sub(r"^((?:Error|Caution): 20% of )permutation replicates(?= have failed to estimate)",
                  r"\1rerandomizations", text)
    text = re.sub(r"^(Caution: \d+ of \d+ )permutation replications(?= failed to estimate)",
                  r"\1rerandomizations", text)
    return text


def _quoted_end(text, start):
    quote = text[start]
    # Apostrophes in ordinary prose are not the start of a quoted user token.
    if quote == "'" and start and text[start - 1].isalnum():
        return None
    end = text.find(quote, start + 1)
    return end + 1 if end >= 0 else None


def _call_end(text, start):
    depth, pos = 1, start
    while pos < len(text):
        if text[pos] in "\"'":
            end = _quoted_end(text, pos)
            if end is not None:
                pos = end
                continue
        if text[pos] == "(":
            depth += 1
        elif text[pos] == ")":
            depth -= 1
            if not depth:
                return pos + 1
        pos += 1
    return None


def message(text):
    """Modern option spelling without rewriting variable names or file paths.

    Function-style option names are translated, while their arguments and
    quoted text remain opaque.  Other function arguments (cluster(), vce(),
    controls(), etc.) are user data too.  Bare flags are recognized only in
    the diagnostic sentences that mention those options.
    """
    # Save notifications consist entirely of a user-selected file name plus a
    # fixed suffix.  Such a name can itself contain option-looking words.
    if re.fullmatch(r"(?:\(file .+ not found\)|file .+ saved)", text):
        return text
    opaque = {}
    for pattern in (
        r" - (.+?\.dta)(?= already exists)",
        r"were written to (.+)(?=\.$)",
        r"contains an unrecognized type: ([^\n]+)",
        r"has text outside parenthesized groups: ([^\n]+)",
    ):
        for match in re.finditer(pattern, text):
            opaque[match.start(1)] = match.end(1)
    parts, plain, pos = [], [], 0

    def flush():
        if plain:
            parts.append(_flag_phrases("".join(plain)))
            plain.clear()

    while pos < len(text):
        if pos in opaque:
            flush()
            end = opaque[pos]
            parts.append(text[pos:end])
            pos = end
            continue
        if text[pos] in "\"'":
            end = _quoted_end(text, pos)
            if end is not None:
                flush()
                parts.append(text[pos:end])
                pos = end
                continue
        match = _CALL.match(text, pos)
        if match:
            end = _call_end(text, match.end())
            if end is not None:
                flush()
                name = match[1]
                body = text[match.end():end - 1]
                # A file such as permute(draws).dta is not an option invocation.
                filename = bool(re.match(r"\.[A-Za-z0-9]", text[end:]))
                if not filename and name in _OPTION_NAMES:
                    name = _OPTION_NAMES[name]
                elif name == "e" and body in _RESULT_NAMES:
                    body = _RESULT_NAMES[body]
                parts.append(name + "(" + body + ")")
                pos = end
                continue
        plain.append(text[pos])
        pos += 1
    flush()
    return "".join(parts)


def finalize(run):
    """Translate only after the regression, replication and plot consumers finish."""
    if not getattr(run.o, "current_syntax", False):
        return
    e = run.e
    for mapping in (e.scalars, e.macros, e.matrices):
        for key, new in _RESULT_NAMES.items():
            if key in mapping:
                mapping[new] = mapping.pop(key)
    for key in ("joint_horiz", "joint_horiz_i", "joint_Choriz", "joint_Choriz_i"):
        e.drop(key)
    e.drop("wdid_suppressjt")
    if e.macros.get("wdid_sgdegenact") == "perm":
        e.macros["wdid_sgdegenact"] = "ri"
    if e.scalars.get("contreat_ndropcells") == 0:
        e.drop("contreat_ndropcells")
    if run.o.impvalues:
        e.macro("wdid_vcespec", f"Ibragimov-Muller, cluster({run.o.cluster})")
    for key, frame in e.matrices.items():
        if _RESULT_TABLE.fullmatch(key):
            frame.columns = [re.sub(r"^(lb|ub)_([0-9p]+)ci(?=_|$)", r"\1\2", str(c)) for c in frame.columns]
    for key, table in e.matrices.items():
        if not (key == "wdidmainresults" or key.startswith("wdidsgresults_")):
            continue
        if table.shape[1] != 7 or table.columns[-1] != "relyr" or "esband_engine" not in e.macros:
            continue
        suffix = "" if key == "wdidmainresults" else "_s" + key.split("_")[-1]
        bounds = np.full((len(table), 2), np.nan)
        for j, row in enumerate(table.index):
            equation = str(row).partition(":")[0]
            if not equation.startswith("ES_"):
                continue
            band = e.matrices.get("esband_" + equation[3:] + suffix)
            if band is None:
                continue
            match = np.flatnonzero(band.loc["relyr"].to_numpy() == table.iloc[j, -1])
            if len(match):
                bounds[j] = band.iloc[:2, match[0]]
        table.insert(6, str(table.columns[4]) + "_sb", bounds[:, 0])
        table.insert(7, str(table.columns[5]) + "_sb", bounds[:, 1])
    for key, value in list(e.macros.items()):
        # Variable names, paths and graph labels are user data. Only messages
        # and the inference description contain option names to translate.
        if key.startswith("caution_") or key == "wdid_vcespec":
            e.macros[key] = message(value)
    run.log.messages = [message(text) for text in run.log.messages]

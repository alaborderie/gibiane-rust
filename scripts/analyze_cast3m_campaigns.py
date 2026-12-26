#!/usr/bin/env python3
"""Offline analysis of the Cast3M 2026 black-box campaigns (1,545 scripts).

Reads only the committed evidence and the notice reconciliation. It never opens
the external suite, runs no script and builds nothing. The notice names are a
frozen copy, never the active inventory.

A campaign is accepted only if it is what its runner writes: every row must be
the row `run_cast3m_2026_blackbox.py` derives from an outcome the engine can
have, and every other file must be the one the runner derives from those rows.
Both are checked by calling the functions of the runner, not a copy of them.

    compare BEFORE AFTER [--out FILE]
        Refuses (exit 2) duplicated, missing or extra scripts, changed inputs or
        hashes, and campaigns that are not comparable. Exit 1 on a regression.
    report --out NEW_DIR
        Writes the aggregated evidence into a new or empty directory.
    report --check [--out DIR]
        Checks the evidence (the committed one by default) is up to date.

No command overwrites a file.

`report` is specific to the study repository: it reads report/evidence, which a
public export does not carry, and exits 2 there. `compare` needs only its two
campaign directories.

"success" is: exit 0, FIN reached, no diagnostic in the output. It is not a
validation: the campaigns hold no number compared with Cast3M, so any
`oracle_cast3m` other than BLOCKED is refused.
"""

import argparse
import collections
import hashlib
import json
import re
import signal
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import run_cast3m_2026_blackbox as runner  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "report" / "evidence"
# The five runs the report is about, oldest first: directory, engine commit, run
# date, SHA-256 of SHA256SUMS. The last one is the state the recommendations start
# from. `report` wants each of them at its own position.
REPORT_RUNS = (
    ("cast3m-2026-blackbox", "29d3268", "2026-12-25 09:47",
     "4913209228e57cb9ae4ed46b4c84aae3d09f335c61488e86fac07f43e94d98ee"),
    ("cast3m-2026-blackbox-202b609", "202b609", "2026-12-25 12:55",
     "0229b4f6cb7c14f2e0ec1d7fc8fe7ecf9b2ebc78ef5a5f0ba641a41b0b1833f8"),
    ("cast3m-2026-blackbox-277b065", "277b065", "2026-12-25 15:57",
     "9c9922a9cc51fd33cd0d6b0ddc0854e04823f14343064c4bf2ac3d2bc8068a63"),
    ("cast3m-2026-blackbox-dbac498", "dbac498", "2026-12-25 18:30",
     "4a0a105f8b4de78bd22ea827be178de5f8bdc7deb4479d51ca6787b2bb30cb0d"),
    ("cast3m-2026-blackbox-6a0d5ac", "6a0d5ac", "2026-12-25 22:54",
     "d6ca091e6799a884acead862427bb493ccf1ad10983d891de7895ad9c407aa3f"),
)
CAMPAIGNS = tuple(EVIDENCE / run[0] for run in REPORT_RUNS)
# The inventory as it was for 6a0d5ac (91cb3725), pinned.
NOTICES = EVIDENCE / "inputs" / "notices-reconciliation-91cb372.json"
NOTICES_SHA256 = "5d79e3d7e5290f53d7e201ff688209c16b79352b27fc89be5777b68fc1e6107d"
OUT = EVIDENCE / "campaign-gain-analysis-6a0d5ac"

# (engine commit, run date) -> SHA-256 of SHA256SUMS. Whatever claims to be one of
# these runs must be that run, byte for byte. A rerun has another date. Pin a later
# run by adding its entry here: REPORT_RUNS does not move.
FROZEN = {(commit, date): manifest for _, commit, date, manifest in REPORT_RUNS}
FROZEN["5cc1dd0", "2026-12-26 00:08"] = (
    "3bb67eea64908fd820c038818e0b76b202094053ae28e6e3cd4e32e0056d9ce4")
# Manifest of a frozen run -> the files added by hand to what its runner wrote. Its
# PROVENANCE.md also goes on under NOTES. Only that exact manifest may do either.
EXTENDED = {FROZEN["5cc1dd0", "2026-12-26 00:08"]:
            ("COMPARISON.md", "compare.py", "comparison.json", "load.log")}
NOTES = b"\n## Additions for this replay"
# Group -> TSV, in the order of the runner.
TSVS = {"dgibi": "dgibi_results.tsv", "verification_Cast3M": "verification_results.tsv"}
# What must be identical for two campaigns to measure the same thing.
SAME = ("campaign", "archive_sha256", "suite_sha256sums_sha256", "limits")
# First failures that name no capability: fixing "them" is not a work item.
OPAQUE = {"parse_syntax", "missing_file", "erre_raised", "undefined_word", "crash", "timeout",
          "step_limit"}
FAMILIES = ("NAVI", "EULE", "DARC")


class Refused(Exception):
    """The evidence cannot be trusted or compared."""


def need(condition, message):
    if not condition:
        raise Refused(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


# Rows ----------------------------------------------------------------------

BOOLEANS = {"True": True, "False": False}
# The engine error kind behind each category `classify` derives from a message.
KINDS = {
    "erre_raised": "UTILISATEUR", "parse_syntax": "SYNTAXE",
    "missing_operator": "OPERATEUR INCONNU", "undefined_word": "OPERANDE",
    "missing_file": "OPERANDE", "step_limit": "VALEUR",
    "missing_keyword_or_option": "NON DISPONIBLE",
    "unsupported_element_or_formulation": "NON DISPONIBLE",
    "operator_gap_operand": "OPERANDE", "operator_gap_value": "VALEUR",
    "operator_gap_arithmetic": "ARITHMETIQUE", "operator_gap_mesh": "MAILLAGE",
    "operator_gap_model": "MODELE", "operator_gap_singular": "MATRICE SINGULIERE",
    "operator_gap_constraints": "BLOCAGES INCOMPATIBLES",
}
CRASHES = {"stack overflow": "overflowed its stack", "memory limit": "memory allocation",
           "panic": "panicked at", "output limit": "", "no summary": ""}


def typed(cells):
    """One TSV line as the row the runner held. ValueError or KeyError if it cannot be.
    Loose spellings that Python accepts are caught by writing the TSV again."""
    row = dict(zip(runner.COLUMNS, cells, strict=True))
    for column in ("parse_seconds", "execute_seconds"):
        if not re.fullmatch(r"\d+\.\d{3}", row[column]):
            raise ValueError(f"{column}={row[column]!r}")
        row[column] = float(row[column])
    row["exit_code"] = int(row["exit_code"]) if row["exit_code"] else None
    row["line"] = int(row["line"]) if row["line"] else ""
    row["warnings"] = int(row["warnings"])
    for column in ("fin_reached", "has_erre"):
        row[column] = BOOLEANS[row[column]]
    # Already without the names the binary knows: nothing is left to subtract.
    row["referenced"] = frozenset(filter(None, row.pop("missing_references").split(",")))
    if not re.fullmatch(r"[0-9a-f]{64}", row["sha256"]):
        raise ValueError("bad sha256")
    return row


class Witness(runner.Vocabulary):
    """A vocabulary under which a message reduces to the recorded text."""

    def __init__(self, text, names=(), words=(), divers=()):
        super().__init__(frozenset(names), (), frozenset(words), frozenset(divers))
        self.text = text

    def template(self, message):
        return self.text


def witness_error(row):
    """(engine error, vocabulary) that `classify` turns into this category and detail,
    when there is one. The caller checks that it does."""
    category, detail = row["category"], row["detail"]
    kind, operator, message, vocabulary = KINDS[category], None, "x", Witness(detail)
    if category == "erre_raised":
        message = detail.replace("ERRE ", "erreur numero ", 1)
    elif category == "missing_operator":
        message, vocabulary = f"de ce nom : {detail}", Witness("", names=[detail])
        if detail == "<script procedure>":
            kind, operator = "NON DISPONIBLE", detail
            message = "operateur Cast3M non disponible"
    elif category == "undefined_word":
        operator = detail.removeprefix("in ")
        message, vocabulary = "x (nom non defini)", Witness("", words=[operator])
        if detail == "in ?":
            operator = None
        elif operator == detail:
            kind = "OPERATEUR INCONNU"
    elif category == "missing_file":
        message, vocabulary = f"fichier {detail} : ", Witness("", divers=[detail])
        if detail == "<no input file declared>":
            message = "OPTI LECT ou OPTI ACQU"
    elif category == "step_limit":
        message = "pas d'execution atteinte"
    elif category != "parse_syntax":
        operator, _, text = detail.partition(": ")
        vocabulary = Witness(text, words=[operator])
    return {"kind": kind, "operator": operator, "message": message,
            "line": row["line"] or None}, vocabulary


def impossible(row):
    """Why the engine and the runner cannot have produced this row, or None."""
    category, detail, code = row["category"], row["detail"], row["exit_code"]
    if row["oracle_cast3m"] != runner.ORACLE:
        # PASS or FAIL would need a compared number, which this format cannot carry.
        return f"oracle_cast3m={row['oracle_cast3m']!r}"
    crashed = re.fullmatch(r"exit (-?\d+)", row["parse_detail"])
    parse_code = int(crashed[1]) if crashed else 0
    for name, value in (("exit_code", code or 0), ("parse exit code", parse_code)):
        if not -signal.NSIG < value < 256:
            return f"{name}={value}"
    if row["line"] != "" and row["line"] < 1:
        return f"line={row['line']}"
    # The runner reads the last MiB of the output: that bounds a list of strings.
    if not 0 <= row["warnings"] < (1 << 20) // 3:
        return f"warnings={row['warnings']}"

    # Stage 2.
    parse, text = row["parse_only"], row["parse_detail"]
    outcome = {"PASS": (0, ""), "TIMEOUT": (None, ""),
               "PARSE_ERROR": (1, " ***** ERREUR ***** SYNTAXE\n x"),
               "CRASH": (parse_code, "")}.get(parse)
    if outcome is None or runner.parse_stage(*outcome, Witness(text)) != (parse, text):
        return f"parse_only={parse!r} with parse_detail={text!r}"
    if parse == "PARSE_ERROR" and not text:
        return "PARSE_ERROR without a message"

    # Stages 3 and 4: an output of the engine that gives this row.
    error, vocabulary, stderr = None, None, ""
    summarised = row["execute"] != "TIMEOUT" and not (category == "crash" and detail in CRASHES)
    if category in KINDS:
        error, vocabulary = witness_error(row)
        if not detail or vocabulary.text != detail and detail.endswith(": "):
            return f"{category} without a message"
    elif category == "crash":
        stderr = CRASHES.get(detail, "")
    stdout = ""
    if summarised:
        if row["internal_check"] == "DIAGNOSTIC_IN_OUTPUT":
            stdout = " ***** ERREUR\n"
        stdout += json.dumps({"status": "error" if error else "ok", "error": error,
                              "finished": row["fin_reached"], "warnings": [""] * row["warnings"]})
        # crates/gibiane-cli/src/lib.rs: 1 on an error or an unwritable output, else 0.
        if code not in ((1,) if error else (0, 1)):
            return f"{row['execute']} {category or 'without failure'} with exit_code={code}"
    made = runner.execute_stage(code, stdout, stderr, vocabulary)
    for column, value in made.items():
        if row[column] != value:
            return (f"{column}={row[column]!r} where the runner writes {value!r} "
                    f"(exit_code={code}, category={category!r})")

    # Both stages: same parser, and only a FIN leaves the rest of a script unread.
    if row["execute"] == "EXIT_0" and parse == "PARSE_ERROR" and not row["fin_reached"]:
        return "EXIT_0 without FIN on a script that does not parse"
    for stage, seconds, limit in ((parse, "parse_seconds", runner.PARSE_TIMEOUT),
                                  (row["execute"], "execute_seconds", runner.EXEC_TIMEOUT)):
        if stage == "TIMEOUT" and row[seconds] < limit:
            return f"TIMEOUT after {seconds}={row[seconds]}"
    return None


# Campaigns -----------------------------------------------------------------

def read_rows(name, group, raw, count):
    """The typed rows of one TSV."""
    lines = raw.decode("utf-8").split("\n")
    need(lines[0].split("\t") == list(runner.COLUMNS), f"{name}: unexpected columns")
    rows = []
    for number, line in enumerate(lines[1:-1], 2):
        try:
            row = typed(line.split("\t"))
        except (ValueError, KeyError) as error:
            raise Refused(f"{name}:{number}: malformed row: {error}") from None
        row["group"] = group
        why = impossible(row)
        need(why is None, f"{name}:{number}: {row['file']}: {why}")
        rows.append(row)
    files = [row["file"] for row in rows]
    repeated = [f for f, n in collections.Counter(files).items() if n > 1]
    need(not repeated, f"{name}: duplicate script {repeated[:3]}")
    need(len(files) == count, f"{name}: {len(files)} scripts, expected {count}")
    need(all(f.startswith(group + "/") and f.endswith(".dgibi") for f in files)
         and files == sorted(files), f"{name}: not the sorted scripts of {group}")
    need(runner.tsv(rows, frozenset()).encode() == raw, f"{name}: not as the runner writes it")
    return rows


def squeezed(value):
    """`value` with the blanks of its strings as the TSVs carry them."""
    if isinstance(value, dict):
        return {squeezed(k): squeezed(v) for k, v in value.items()}
    if isinstance(value, list):
        return [squeezed(v) for v in value]
    return re.sub(r"\s+", " ", value) if isinstance(value, str) else value


def same_document(name, raw, document, expected):
    for key in {**expected, **document}:
        need(key in document and key in expected
             and json.dumps(squeezed(document[key])) == json.dumps(expected[key]),
             f"{name} and the TSVs disagree on {key}")
    need(raw == (json.dumps(document, indent=1) + "\n").encode()
         and list(document) == list(expected), f"{name}: not as the runner writes it")


def check_summary(raw, rows):
    """summary.json: what no TSV holds must be well formed, the rest is recomputed."""
    summary = json.loads(raw)
    commit, binary, suite = (summary[k] for k in
                             ("engine_commit", "binary_sha256", "suite_sha256sums_sha256"))
    need(re.fullmatch(r"[0-9a-f]{7,40}", commit), f"summary.json: engine_commit={commit!r}")
    need(all(re.fullmatch(r"[0-9a-f]{64}", h) for h in (binary, suite)), "summary.json: bad hash")
    jobs = summary["limits"]["jobs"]
    names, known = (summary["catalogue"][k] for k in ("notice_names", "known_to_binary"))
    need(all(type(n) is int for n in (jobs, names, known)) and 1 <= jobs <= 4
         and 0 <= known <= names, "summary.json: bad limits or catalogue")
    missing = frozenset().union(*(r["referenced"] for r in rows))
    need(len(missing) <= names - known,
         "summary.json and the TSVs disagree on catalogue: more missing names than it leaves")
    same_document("summary.json", raw, summary, {
        "campaign": "cast3m-2026-blackbox",
        "engine_commit": commit,
        "binary_sha256": binary,
        "archive_sha256": runner.ARCHIVE_SHA256,
        "suite_sha256sums_sha256": suite,
        "limits": {"jobs": jobs, "parse_timeout_s": runner.PARSE_TIMEOUT,
                   "execute_timeout_s": runner.EXEC_TIMEOUT,
                   "address_space_bytes": runner.MEMORY_LIMIT, "output_bytes": runner.OUTPUT_LIMIT},
        "catalogue": {"notice_names": names, "known_to_binary": known},
        "groups": {g: runner.totals([r for r in rows if r["group"] == g]) for g in TSVS},
        "all": runner.totals(rows),
        "oracle": {"status": runner.ORACLE, "compared": 0, "of": len(rows)},
        "highlights": runner.highlights(rows),
    })
    return summary


def check_taxonomy(raw, rows):
    """taxonomy.json: all recomputed but `engine_word`, a fact about our sources."""
    document = json.loads(raw)
    words = {entry["name"] for entry in document["static_missing_references"]
             if entry["engine_word"] is True}
    same_document("taxonomy.json", raw, document, runner.taxonomy(rows, frozenset(), words))


def check_provenance(raw, summary, scripts):
    """(output path, run date) of PROVENANCE.md, whose other facts are recomputed."""
    text = runner.PROVENANCE.format(
        jobs=summary["limits"]["jobs"], options="@options@", date="@date@",
        commit=summary["engine_commit"], binary=summary["binary_sha256"],
        archive=summary["archive_sha256"], host="@host@", parse=runner.PARSE_TIMEOUT,
        execute=runner.EXEC_TIMEOUT, memory=runner.MEMORY_LIMIT // 1024**3,
        output=runner.OUTPUT_LIMIT // 1024**2, cases=scripts, out="@out@")
    pattern = re.escape(text)
    for name, field in (("options", r"(?: --binary [^\n]+ --out (?P<option>[^\n]+))?"),
                        ("date", r"(?P<date>\d{4}-\d\d-\d\d \d\d:\d\d)"),
                        ("host", r"[^\n]+"), ("out", r"(?P<out>[^\n]+)")):
        pattern = pattern.replace(f"@{name}@", field)
    found = re.fullmatch(pattern, raw.decode("utf-8"))
    need(found and found["option"] in (None, found["out"]),
         "PROVENANCE.md and summary.json disagree")
    return found["out"], found["date"]


def load(directory, expected=runner.EXPECTED):
    """(summary, {file: row}) of one campaign, after integrity checks."""
    directory = Path(directory)
    need(directory.is_dir(), f"{directory}: not a campaign directory")
    try:
        return load_checked(directory, expected)
    except Refused as refusal:
        raise Refused(f"{directory.name}: {refusal}") from None
    except (ValueError, KeyError, TypeError, AttributeError) as error:
        raise Refused(f"{directory.name}: malformed evidence: {error!r}") from None


def load_checked(directory, expected):
    contents = {}
    for name in runner.OUTPUT_FILES:
        need((directory / name).is_file(), f"{name} is missing")
        contents[name] = (directory / name).read_bytes()
    manifest = contents.pop("SHA256SUMS")
    extras = EXTENDED.get(hashlib.sha256(manifest).hexdigest(), ())
    for name in extras:
        need((directory / name).is_file(), f"{name} is missing")
        contents[name] = (directory / name).read_bytes()
    listed = [line.partition("  ") for line in manifest.decode("utf-8").splitlines()]
    sums = {Path(path).name: value for value, _, path in listed}
    need(len(listed) == len(sums) and sums.keys() == contents.keys(),
         "SHA256SUMS does not list each file once")
    for name, raw in contents.items():
        need(sums[name] == hashlib.sha256(raw).hexdigest(), f"{name} hash mismatch")
    rows = [row for group, name in TSVS.items()
            for row in read_rows(name, group, contents[name], expected[group])]
    summary = check_summary(contents["summary.json"], rows)
    check_taxonomy(contents["taxonomy.json"], rows)
    provenance = contents["PROVENANCE.md"]
    if extras:
        provenance = provenance.partition(NOTES)[0]
    out, date = check_provenance(provenance, summary, len(rows))
    need(manifest == "".join(f"{sums[n]}  {out}/{n}\n" for n in sorted(sums)).encode(),
         "SHA256SUMS: not as the runner writes it")
    pinned = FROZEN.get((summary["engine_commit"], date))
    need(pinned in (None, hashlib.sha256(manifest).hexdigest()),
         f"not the frozen {summary['engine_commit']} campaign it claims to be")
    return summary, {row["file"]: row for row in rows}


def success(row):
    return (row["execute"] == "EXIT_0" and row["fin_reached"]
            and row["internal_check"] in ("EXIT_0_UNCHECKED", "EXIT_0_WITH_WARNINGS"))


def stop(row):
    return (row["category"], row["detail"], row["line"])


def movement(before, after):
    """Where a script that fails twice stops now. A later line is not a gain."""
    if stop(before) == stop(after):
        return "same_stop"
    old, new = before["line"], after["line"]
    if "" in (old, new):
        return "unknown_position"
    return ("later_line" if new > old
            else "earlier_line" if new < old else "same_line_other_error")


def comparable(one, other):
    """Both loaded campaigns measured the same scripts under the same conditions."""
    (before_summary, before), (after_summary, after) = one, other
    names = f"{before_summary['engine_commit']} and {after_summary['engine_commit']}"
    for key in SAME:
        need(before_summary.get(key) == after_summary.get(key), f"{names} differ on {key}")
    missing, extra = sorted(before.keys() - after.keys()), sorted(after.keys() - before.keys())
    need(not missing and not extra, f"{names}: scripts missing {missing[:3]}, added {extra[:3]}")
    changed = sorted(f for f in before if before[f]["sha256"] != after[f]["sha256"])
    need(not changed, f"{names}: {len(changed)} inputs changed, first: {changed[:3]}")
    # `has_erre` is read in the script itself: the same bytes give the same answer.
    differ = sorted(f for f in before if before[f]["has_erre"] != after[f]["has_erre"])
    need(not differ, f"{names} differ on has_erre for the same input: {differ[:3]}")


def compare(before_dir, after_dir, expected=runner.EXPECTED):
    one, other = load(before_dir, expected), load(after_dir, expected)
    comparable(one, other)
    (before_summary, before), (after_summary, after) = one, other

    files = sorted(before)
    gains = [f for f in files if success(after[f]) and not success(before[f])]
    regressions = [f for f in files if success(before[f]) and not success(after[f])]
    moves = collections.defaultdict(list)
    for f in files:
        if not success(before[f]) and not success(after[f]):
            moves[movement(before[f], after[f])].append(f)

    def described(names, rows):
        return [{"file": f, "warnings": rows[f]["warnings"],
                 "has_erre": rows[f]["has_erre"],
                 "stop": " | ".join(str(x) for x in stop(rows[f]) if x)} for f in names]

    def side(rows):
        won = [r for r in rows.values() if success(r)]
        return {
            "success": len(won),
            "success_without_warning": sum(r["warnings"] == 0 for r in won),
            "success_with_warnings": sum(r["warnings"] != 0 for r in won),
            "success_with_erre_word": sum(r["has_erre"] for r in won),
            "fin_reached": sum(r["fin_reached"] for r in rows.values()),
            "erre_raised": sum(r["internal_check"] == "ERRE_RAISED" for r in rows.values()),
            "cast3m_validated": sum(r["oracle_cast3m"] == "PASS" for r in rows.values()),
            "cast3m_disagreed": sum(r["oracle_cast3m"] == "FAIL" for r in rows.values()),
        }

    clean = lambda row: success(row) and row["warnings"] == 0
    return {
        "before": {"engine_commit": before_summary["engine_commit"], **side(before)},
        "after": {"engine_commit": after_summary["engine_commit"], **side(after)},
        "scripts": len(files),
        "gross_gains": len(gains),
        "regressions": len(regressions),
        "net_gain": len(gains) - len(regressions),
        "net_gain_without_warning": (sum(map(clean, after.values()))
                                     - sum(map(clean, before.values()))),
        "gains": described(gains, after),
        "regressed": described(regressions, after),
        "new_warnings_on_success": [
            f for f in files if success(before[f]) and success(after[f])
            and after[f]["warnings"] > before[f]["warnings"]],
        "new_erre_raised": [f for f in files if after[f]["internal_check"] == "ERRE_RAISED"
                            and before[f]["internal_check"] != "ERRE_RAISED"],
        "cleared_erre_raised": [f for f in files if before[f]["internal_check"] == "ERRE_RAISED"
                                and after[f]["internal_check"] != "ERRE_RAISED"],
        "cast3m_newly_validated": [f for f in files if after[f]["oracle_cast3m"] == "PASS"
                                   and before[f]["oracle_cast3m"] != "PASS"],
        "displacements": {k: {"scripts": len(v), "files": v} for k, v in sorted(moves.items())},
    }


# Ceilings -----------------------------------------------------------------

def first_capability(row):
    """The work item the first failure names, or None when it names none."""
    category, detail = row["category"], row["detail"]
    if category == "missing_operator" and not detail.startswith("<"):
        return f"op:{detail}"
    if category in OPAQUE or "<unmatched message>" in detail or detail.startswith("<"):
        return None
    return f"gap:{detail}"


def requirements(row):
    """First measured stop plus static names, or None when the stop is opaque.
    A lower bound on the work: what lies after the first stop is unseen."""
    first = first_capability(row)
    if first is None:
        return None
    return frozenset({first} | {f"op:{n}" for n in row["referenced"]})


def plan(needs, steps):
    """Greedy bundles: most scripts whose whole known set is covered per new item."""
    done, left, lots = set(), dict(needs), []
    for _ in range(steps):
        if not left:
            break
        sets = collections.Counter(frozenset(n - done) for n in left.values())

        def covered(bundle):
            return sum(c for s, c in sets.items() if s <= bundle)

        best = min((s for s in sets if s),
                   key=lambda s: (-covered(s) / len(s), -covered(s), len(s), sorted(s)))
        done |= best
        won = sorted(f for f, n in left.items() if n <= done)
        for f in won:
            del left[f]
        lots.append((sorted(best), won))
    return lots


def calibration(history):
    """What happened, between consecutive campaigns, to failing scripts whose
    diagnostic changed. A change does not show that the old cause was fixed."""
    buckets = {k: [0, 0] for k in ("0", "1", "2+")}
    changed, earlier, steps = set(), 0, []
    for (older, before), (newer, after) in zip(history, history[1:]):
        steps.append([older["engine_commit"], newer["engine_commit"]])
        for f, row in before.items():
            now = after[f]
            if success(row) or (row["category"], row["detail"]) == (now["category"], now["detail"]):
                continue
            others = len(row["referenced"] - {row["detail"]})
            bucket = buckets["0" if not others else "1" if others == 1 else "2+"]
            bucket[0] += 1
            bucket[1] += success(now)
            changed.add(f)
            earlier += not success(now) and movement(row, now) == "earlier_line"
    return {
        "steps": steps,
        "diagnostic_changes": sum(n for n, _ in buckets.values()),
        "then_success": sum(s for _, s in buckets.values()),
        "distinct_scripts": len(changed),
        "to_an_earlier_line": earlier,
        "by_other_static_names": {k: {"diagnostic_changes": n, "then_success": s}
                                  for k, (n, s) in buckets.items()},
    }


def static_bias(rows):
    ok = [r for r in rows.values() if success(r)]
    named = [r for r in rows.values() if r["category"] == "missing_operator"]
    noise = collections.Counter(n for r in ok for n in r["referenced"])
    return {
        "successful_scripts": len(ok),
        "successful_scripts_still_naming_a_missing_operator": sum(bool(r["referenced"]) for r in ok),
        "names_present_in_successful_scripts": dict(sorted(noise.items(),
                                                           key=lambda kv: (-kv[1], kv[0]))),
        "missing_operator_stops": len(named),
        "of_which_named_by_the_static_scan": sum(r["detail"] in r["referenced"] for r in named),
    }


def top(counter, limit):
    return [{"name": k, "scripts": v}
            for k, v in sorted(counter.items(), key=lambda kv: (-kv[1], kv[0]))[:limit]]


def family(history, key, members):
    """One first-failure family: its static chain and its measured past."""
    rows = history[-1][1]
    needs = {f: requirements(rows[f]) for f in members}
    past = collections.Counter()
    for f in members:
        chain = []
        for _, campaign in history:
            row = campaign[f]
            label = f"{row['category']} | {row['detail']}"
            if not chain or chain[-1] != label:
                chain.append(label)
        past[" -> ".join(chain)] += 1
    static = collections.Counter(n for f in members for n in rows[f]["referenced"])
    lots, total = [], 0
    for items, won in plan({f: n for f, n in needs.items() if n is not None}, 4):
        total += len(won)
        lots.append({"add": items, "static_ceiling_gain": len(won), "cumulative": total})
    return {
        "first_failure": key,
        "scripts": len(members),
        "with_erre_word": sum(rows[f]["has_erre"] for f in members),
        "other_static_names": {
            k: sum(test(len(rows[f]["referenced"] - {rows[f]["detail"]})) for f in members)
            for k, test in (("0", lambda n: n == 0), ("1", lambda n: n == 1),
                            ("2", lambda n: n == 2), ("3+", lambda n: n >= 3))},
        "frequent_static_names": top(static, 10),
        "greedy_static_chain": lots,
        "measured_stop_history": top(past, 3),
        "after_current_stop": "unknown: never executed past it",
    }


def report(campaigns=CAMPAIGNS, notices=NOTICES, expected=runner.EXPECTED, runs=REPORT_RUNS):
    history = [load(c, expected) for c in campaigns]
    # An intact campaign is not enough: each position has one directory and one manifest.
    need(len(campaigns) == len(runs), f"report: {len(campaigns)} campaigns, expected {len(runs)}")
    for position, (directory, (name, *_, manifest)) in enumerate(zip(campaigns, runs), 1):
        directory = Path(directory)
        need(directory.name == name and digest(directory / "SHA256SUMS") == manifest,
             f"report: campaign {position} is not the run expected there, {name}")
    for campaign in history[:-1]:
        comparable(campaign, history[-1])
    need(Path(notices) != NOTICES or digest(NOTICES) == NOTICES_SHA256,
         f"{NOTICES.name}: not the frozen inventory snapshot")
    rows = history[-1][1]
    failing = {f: r for f, r in rows.items() if not success(r)}
    groups = collections.defaultdict(list)
    for f, row in sorted(failing.items()):
        groups[f"{row['category']} | {row['detail']}"].append(f)
    needs = {f: requirements(r) for f, r in failing.items()}
    opaque = [f for f, n in needs.items() if n is None]
    needs = {f: n for f, n in needs.items() if n is not None}

    statuses = {n["name"].upper(): (n["dispatch_status"], n["v1_ids"])
                for n in json.loads(Path(notices).read_text(encoding="utf-8"))["notices"]}
    # Names some successful script carries: proven able to be harmless (keyword,
    # user name, branch never run), not proven harmless everywhere.
    noise = {f"op:{n}" for n in static_bias(rows)["names_present_in_successful_scripts"]}
    lots, done, added = [], 0, set()
    for number, (items, won) in enumerate(plan(needs, 15), 1):
        done += len(won)
        added |= set(items)
        names = [i[3:] for i in items if i.startswith("op:")]
        lots.append({
            "lot": number, "add": items, "static_ceiling_gain": len(won), "cumulative": done,
            # A measured stop stays required even when its name is noise elsewhere.
            "cumulative_ignoring_harmless_names": sum(
                (n - noise) | {first_capability(rows[f])} <= added for f, n in needs.items()),
            "cumulative_first_stop_removed": sum(first_capability(rows[f]) in added for f in needs),
            "with_erre_word": sum(rows[f]["has_erre"] for f in won),
            "notice_status": {n: {"dispatch_status": statuses.get(n, ("no_notice", []))[0],
                                  "v1_ids": statuses.get(n, ("", []))[1]} for n in names},
            "files": won,
        })

    ranked = sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    # Families closest to completion: most scripts with nothing else in sight.
    nearest = sorted(
        (kv for kv in ranked if needs.get(kv[1][0]) is not None),
        key=lambda kv: (-sum(len(needs[f]) == 1 for f in kv[1]), -len(kv[1]), kv[0]))
    chosen = [kv for kv in ranked if any(kv[0].endswith(f"formulation {n}") for n in FAMILIES)]
    chosen += [kv for kv in nearest[:12] if kv not in chosen]

    return {
        "analysis.json": {
            "inputs": [{"engine_commit": s["engine_commit"], "directory": c.name,
                        "sha256sums": digest(Path(c) / "SHA256SUMS")}
                       for c, (s, _) in zip(map(Path, campaigns), history)],
            "scripts": len(rows),
            "success": len(rows) - len(failing),
            "failing": len(failing),
            "failing_with_opaque_stop": len(opaque),
            "failing_with_named_stop": len(needs),
            "named_stop_and_no_other_static_name": sum(len(n) == 1 for n in needs.values()),
            "first_failure_families": [{"name": k, "scripts": len(v)} for k, v in ranked[:30]],
            "static_bias": static_bias(rows),
            "calibration": calibration(history),
            "families": [family(history, k, v) for k, v in chosen],
        },
        "lots.json": lots,
        "compare-dbac498-6a0d5ac.json": compare(campaigns[-2], campaigns[-1], expected),
    }


def render(documents):
    """{file name: exact bytes}, manifest included."""
    contents = {name: (json.dumps(value, indent=1, ensure_ascii=False) + "\n").encode()
                for name, value in documents.items()}
    contents["SHA256SUMS"] = "".join(
        f"{hashlib.sha256(raw).hexdigest()}  {name}\n"
        for name, raw in sorted(contents.items())).encode()
    return contents


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    two = sub.add_parser("compare")
    two.add_argument("before", type=Path)
    two.add_argument("after", type=Path)
    two.add_argument("--out", type=Path)
    one = sub.add_parser("report")
    one.add_argument("--out", type=Path)
    one.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    try:
        if args.command == "compare":
            result = compare(args.before, args.after)
            if args.out:
                # "x": never overwrite a file, evidence included.
                with open(args.out, "x", encoding="utf-8") as stream:
                    stream.write(json.dumps(result, indent=1) + "\n")
            print(json.dumps({k: result[k] for k in
                              ("before", "after", "gross_gains", "regressions", "net_gain",
                               "net_gain_without_warning")}
                             | {"displacements": {k: v["scripts"]
                                                  for k, v in result["displacements"].items()}}))
            return 1 if result["regressions"] else 0
        if args.check:
            out = args.out or OUT
            stale = [n for n, raw in render(report()).items()
                     if not (out / n).is_file() or (out / n).read_bytes() != raw]
            print(f"stale: {stale}" if stale else "up to date")
            return 1 if stale else 0
        need(args.out, "report needs --check, or --out naming a new directory")
        need(not args.out.exists() or args.out.is_dir() and not any(args.out.iterdir()),
             f"{args.out}: not empty, nothing is overwritten")
        contents = render(report())
        args.out.mkdir(parents=True, exist_ok=True)
        for name, raw in contents.items():
            with open(args.out / name, "xb") as stream:
                stream.write(raw)
        print(f"{len(contents)} files in {args.out}")
        return 0
    except (Refused, OSError) as refusal:
        print(f"refused: {refusal}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())

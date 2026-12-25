#!/usr/bin/env python3
"""Black-box campaign of `gibiane` on the external, read-only Cast3M 2026 suite.

Nothing from the suite is copied into the repository. The evidence holds only
file names, hashes, exit codes, error categories, operator and keyword names,
timings and counts. Error messages are never stored: each is matched against
the message templates of our own Rust sources, and what the template captured
is kept only when it is a single token: a known name or, outside quotes, a
four-letter keyword. Quoted text is kept only when it is one approved token.

Stages, kept apart for every case:
  1 inventoried     listed and hash-verified
  2 parse_only      gibiane --parse-only          PASS | PARSE_ERROR | TIMEOUT | CRASH
  3 execute         gibiane --json-summary        EXIT_0 | RUNTIME_ERROR | TIMEOUT
  4 internal_check  what the run itself reported  never a PASS
  5 oracle_cast3m   BLOCKED (Mach-O arm64 binary, Linux x86_64 host)

Usage: python3 -B scripts/run_cast3m_2026_blackbox.py [--jobs 3] [--binary FILE --out DIR] [--archive DIR]

Without --binary the campaign is the pinned 29d3268 one. With --binary it measures HEAD:
FILE must be the locked release build of HEAD, and --out must be another directory.
"""

import argparse
import collections
import concurrent.futures
import hashlib
import json
import os
import platform
import re
import resource
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BENCHMARK = Path(str(Path.home()) + "/.local/share/gibiane-benchmark")
SUITE = BENCHMARK / "cast3m-2026-macos-arm64-dd882fe9"
EVIDENCE = ROOT / "report" / "evidence" / "cast3m-2026-blackbox"
OUTPUT_FILES = ("summary.json", "taxonomy.json", "dgibi_results.tsv",
                "verification_results.tsv", "PROVENANCE.md", "SHA256SUMS")
ENGINE_COMMIT = "29d3268"
BINARY_SHA256 = "31d8b1ab9bf18c3d20ecb3dc9cd3dd7e5cf651acf5abe7ed834c2feb765813c3"
ARCHIVE_SHA256 = "dd882fe9af7ad25922c192caf377490ea7d854e616a4659d69a6ac5998a33985"
EXPECTED = {"dgibi": 1533, "verification_Cast3M": 12}
HIGHLIGHTS = ("poutre1", "traction", "waam1", "waam6", "test_deconv1", "test_deconv2")
PARSE_TIMEOUT = 5.0
EXEC_TIMEOUT = 8.0
MEMORY_LIMIT = 2 * 1024**3
OUTPUT_LIMIT = 32 * 1024**2
ORACLE = "BLOCKED"


class SuiteError(Exception):
    """The external suite or the binary is not the one this campaign is about."""


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


# Stage 1 ----------------------------------------------------------------

def inventory(suite, expected=EXPECTED, archive=ARCHIVE_SHA256):
    """Verified cases as (group, relative path, sha256), plus inventory.json."""
    meta = json.loads((suite / "inventory.json").read_text(encoding="utf-8"))
    if meta["sha256"] != archive:
        raise SuiteError("inventory.json names another archive")
    sums = {}
    for line in (suite / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split(None, 1)
        sums[name.lstrip("*")] = digest
    cases = []
    for group, count in expected.items():
        found = sorted(p.relative_to(suite).as_posix() for p in (suite / group).rglob("*.dgibi"))
        listed = sorted(n for n in sums if n.startswith(group + "/") and n.endswith(".dgibi"))
        if found != listed:
            raise SuiteError(f"{group}: files and SHA256SUMS differ")
        if len(found) != count or meta["counts"][group] != count:
            raise SuiteError(f"{group}: expected {count} cases, found {len(found)}")
        for name in found:
            if sha256(suite / name) != sums[name]:
                raise SuiteError(f"{name}: hash mismatch")
            cases.append((group, name, sums[name]))
    return cases, meta


# Vocabulary of the sanitiser --------------------------------------------

def catalogue(suite):
    """Cast3M operator and procedure names: the notice file names, nothing else."""
    return frozenset(p.stem.upper() for p in (suite / "notice").glob("*.notice"))


def known_name(word, names):
    word = word.upper()
    if word in names:
        return word
    return word[:4] if len(word) > 4 and word[:4] in names else None


# Comments and char literals are consumed first: a quote inside them would
# otherwise shift every following string boundary.
_LITERAL = re.compile(r"""//[^\n]*|'(?:\\.|[^'\\\n])'|"((?:[^"\\]|\\.)*)\"""" , re.S)


def engine_templates(source_root=ROOT / "crates"):
    """Our own message format strings, as (regex, template), most literal first,
    and the upper-case words they contain."""
    templates, words = {}, set()
    for path in sorted(source_root.glob("*/src/**/*.rs")):
        for literal in filter(None, _LITERAL.findall(path.read_text(encoding="utf-8"))):
            literal = re.sub(r"\\\n\s*", "", literal).replace('\\"', '"')
            # Whole literals too: type and formulation names are interpolated.
            words.add(literal)
            words.update(re.findall(r"[A-Z][A-Z0-9_]+", literal))
            if "{{" in literal:
                continue
            parts = re.split(r"\{[^{}]*\}", literal)
            weight = len("".join(parts).strip())
            # A bare "{}" or a short fragment would swallow any message. A
            # leading operator name ("MANU {}") is specific enough.
            if weight < 6 and not re.match(r"[A-Z]{4} $", parts[0]):
                continue
            pattern = "(.*?)".join(re.escape(p) for p in parts)
            templates[literal] = (weight, re.compile(pattern, re.S))
    ordered = sorted(templates.items(), key=lambda kv: (-kv[1][0], kv[0]))
    return [(regex, literal) for literal, (_, regex) in ordered], frozenset(words)


# One identifier or keyword: no blank, no semicolon, no second token.
_TOKEN = r"[A-Za-z_][A-Za-z0-9_]*"
# From the first opening quote to the last closing one, so that quotes inside a
# script string cannot split it. A French elision (l'operande) opens nothing.
_QUOTED = re.compile(r"(?<![A-Za-z])'(.*)'(?![A-Za-z])", re.S)


class Vocabulary:
    def __init__(self, names, templates, words, divers=frozenset()):
        self.names, self.templates, self.words, self.divers = names, templates, words, divers

    def operator(self, name):
        if name is None:
            return ""
        # Infix operators and the one-letter D and C are the engine's own.
        if len(name) == 1 or re.fullmatch(r"[^\w\s;]{2}", name):
            return name
        if re.fullmatch(_TOKEN, name) and (name in self.words or name in self.names):
            return name
        return "<script procedure>"

    def capture(self, text):
        """A captured piece of a message, reduced to what may be published."""
        text = text.strip()
        # A single character that is neither letter nor digit is syntax, not content.
        if not text or len(text) == 1 and not text.isalnum():
            return text
        item = re.fullmatch(r"(ENTIER|FLOTTANT) .*", text)
        if item:
            return f"<{item[1]}>"
        if "'" in text or '"' in text:
            quoted = re.fullmatch(rf"(?:(?:MOT|symbole) )?'({_TOKEN})'", text)
            return (quoted and self.approved(quoted[1])) or "<STR>"
        text = re.sub(r" \(nom non defini\)$|^symbole ", "", text)
        if re.fullmatch(r"[-+*/=().,:<>]{1,2}", text):
            return text
        if text.isdigit():
            return "<n>"
        if not re.fullmatch(_TOKEN, text):
            return "<TOKEN>"
        # Gibiane reads keywords on their first four letters.
        return self.approved(text) or text.upper()[:4]

    def approved(self, token):
        """The token as our sources or the catalogue spell it, or None."""
        if token in self.words:
            return token
        upper = token.upper()
        return upper if upper in self.words or upper in self.names else None

    def template(self, message):
        span = _QUOTED.search(message)
        # Anything but one token between quotes: no capture touching it survives.
        start, stop = span.span() if span and not re.fullmatch(_TOKEN, span[1]) else (0, 0)
        for regex, literal in self.templates:
            match = regex.fullmatch(message)
            if match:
                pieces = re.split(r"(\{[^{}]*\})", literal)
                captured = iter(match.groups())
                for group, i in enumerate(range(1, len(pieces), 2), 1):
                    value = next(captured)
                    if match.start(group) < stop and match.end(group) > start:
                        pieces[i] = "<STR>"
                        continue
                    # A placeholder the template itself quotes holds quoted text.
                    if pieces[i - 1].endswith("'") and pieces[i + 1].startswith("'"):
                        value = f"'{value}'"
                    pieces[i] = self.capture(value)
                return "".join(pieces)
        return "<unmatched message>"


def classify(error, vocab):
    """(category, detail) for the error that stopped a run or a parse."""
    kind, message = error["kind"], error["message"]
    operator = vocab.operator(error.get("operator"))

    if kind == "UTILISATEUR":
        number = re.fullmatch(r"erreur numero (-?\d+)", message)
        return "erre_raised", f"ERRE {number[1]}" if number else "ERRE <message>"
    if kind == "SYNTAXE":
        return "parse_syntax", vocab.template(message)

    undefined = re.search(r"(?:: |symbole |MOT ')?([^\s':]+) \(nom non defini\)", message)
    if kind == "OPERATEUR INCONNU" or undefined:
        unknown = undefined or re.search(r"de ce nom : (?:symbole |MOT ')?([^\s']+)", message)
        name = known_name(unknown[1], vocab.names) if unknown else None
        if name:
            return "missing_operator", name
        if kind == "OPERATEUR INCONNU":
            return "undefined_word", "<not in the Cast3M catalogue>"
        return "undefined_word", f"in {operator or '?'}"
    if kind == "NON DISPONIBLE" and "operateur Cast3M non disponible" in message:
        return "missing_operator", known_name(error.get("operator") or "", vocab.names) or operator

    file = re.match(r"fichier (.*?) : ", message, re.S)
    if file or re.search(r"No such file|fichier .*(introuvable|absent)", message):
        name = Path(file[1]).name if file else ""
        return "missing_file", name if name in vocab.divers else "<auxiliary file>"
    if "OPTI LECT ou OPTI ACQU" in message:
        return "missing_file", "<no input file declared>"

    detail = f"{operator or '-'}: {vocab.template(message)}"
    if kind == "NON DISPONIBLE":
        if re.search(r"formulation|element|MODE|coque|materiau|modele", detail):
            return "unsupported_element_or_formulation", detail
        return "missing_keyword_or_option", detail
    if "pas d'execution atteinte" in message:
        return "step_limit", "max-steps"
    return "operator_gap_" + {
        "OPERANDE": "operand", "VALEUR": "value", "ARITHMETIQUE": "arithmetic",
        "MAILLAGE": "mesh", "MODELE": "model", "MATRICE SINGULIERE": "singular",
        "BLOCAGES INCOMPATIBLES": "constraints",
    }.get(kind, "other"), detail


# Static scan: which catalogued operators a script names ------------------

def referenced_names(source, names):
    """Catalogued names a script mentions and does not define itself. A static
    heuristic: it reads words, it does not run or resolve anything."""
    text = "\n".join(line for line in source.splitlines() if not line.startswith("*"))
    text = re.sub(r"'[^'\n]*'", " ", text).upper()
    end = re.search(r"(?:^|;)\s*FIN\s*;", text)
    if end:
        text = text[:end.start()]
    defined = set(re.findall(r"\b(?:DEBP\w*|REPE\w*)\s+([A-Z_@&][\w@&]*)", text))
    for targets in re.findall(r"(?:^|;)\s*((?:[A-Z_@&][\w@&]*\s+)*[A-Z_@&][\w@&]*)\s*=", text):
        defined.update(targets.split())
    for params in re.findall(r"([A-Z_@&][\w@&]*)\s*\*\s*[A-Z]", text):
        defined.add(params)
    found = set()
    for match in re.finditer(r"(?<![\w.@&])[A-Z_@&][\w@&]*", text):
        word = match[0]
        if word in defined or text[:match.start()].rstrip().endswith("."):
            continue
        name = known_name(word, names)
        if name and name not in defined:
            found.add(name)
    return found


# Running ----------------------------------------------------------------

def limits():
    resource.setrlimit(resource.RLIMIT_AS, (MEMORY_LIMIT, MEMORY_LIMIT))
    resource.setrlimit(resource.RLIMIT_FSIZE, (OUTPUT_LIMIT, OUTPUT_LIMIT))
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))


def sandbox(work):
    """No network, whole file system read-only except the working directory."""
    return ["bwrap", "--unshare-net", "--unshare-pid", "--die-with-parent",
            "--ro-bind", "/", "/", "--dev", "/dev", "--bind", work, work, "--chdir", work, "--"]


def run_once(command, timeout, divers, wrap=sandbox):
    """(return code or None on timeout, stdout, stderr, seconds)."""
    with tempfile.TemporaryDirectory(prefix="c3m-") as work, \
            tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        env = {"PATH": "/usr/bin:/bin", "HOME": work, "LANG": "C.UTF-8", "CASTEM_DIVERS": str(divers)}
        start = time.monotonic()
        process = subprocess.Popen(wrap(work) + command, cwd=work, env=env, stdin=subprocess.DEVNULL,
                                   stdout=out, stderr=err, preexec_fn=limits, start_new_session=True)
        try:
            code = process.wait(timeout)
        except subprocess.TimeoutExpired:
            code = None
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()
        seconds = time.monotonic() - start
        texts = []
        for stream in (out, err):
            size = stream.seek(0, os.SEEK_END)
            stream.seek(max(0, size - (1 << 20)))
            texts.append(stream.read().decode("utf-8", "replace"))
    return code, texts[0], texts[1], seconds


def summary_line(stdout):
    lines = stdout.rstrip("\n").rsplit("\n", 1)
    try:
        report = json.loads(lines[-1])
    except ValueError:
        return None
    return report if isinstance(report, dict) and "status" in report else None


def parse_stage(code, stdout, vocab):
    if code is None:
        return "TIMEOUT", ""
    if code == 0:
        return "PASS", ""
    head = re.match(r" \*{5} ERREUR \*{5} SYNTAXE(?: \(ligne (\d+)\))?\n (.*)", stdout.rstrip("\n"), re.S)
    if code == 1 and head:
        return "PARSE_ERROR", vocab.template(head[2])
    return "CRASH", f"exit {code}"


def execute_stage(code, stdout, stderr, vocab):
    """Stages 3 and 4 and the failure, from one execution."""
    row = {"execute": "RUNTIME_ERROR", "internal_check": "NOT_REACHED", "exit_code": code,
           "category": "", "detail": "", "line": "", "warnings": 0, "fin_reached": False}
    if code is None:
        row.update(execute="TIMEOUT", category="timeout", detail=f"execute > {EXEC_TIMEOUT:g} s")
        return row
    report = summary_line(stdout)
    if report is None:
        reason = ("stack overflow" if "overflowed its stack" in stderr
                  else "memory limit" if "memory allocation" in stderr
                  else "output limit" if code in (-signal.SIGXFSZ, 128 + signal.SIGXFSZ)
                  else "panic" if "panicked at" in stderr else "no summary")
        row.update(category="crash", detail=reason)
        return row
    row.update(warnings=len(report["warnings"]), fin_reached=report["finished"])
    error = report["error"]
    if error is None and code == 0:
        diagnostic = re.search(r"^ \*{5} ERREUR", stdout, re.M)
        row.update(execute="EXIT_0", internal_check=(
            "DIAGNOSTIC_IN_OUTPUT" if diagnostic else
            "EXIT_0_WITH_WARNINGS" if report["warnings"] else "EXIT_0_UNCHECKED"))
        return row
    if error is None:
        row.update(category="crash", detail=f"exit {code} without error")
        return row
    row["category"], row["detail"] = classify(error, vocab)
    row["line"] = error["line"] or ""
    row["internal_check"] = "ERRE_RAISED" if error["kind"] == "UTILISATEUR" else "ENGINE_DIAGNOSTIC"
    return row


def run_case(case, suite, binary, vocab, wrap=sandbox):
    group, name, digest = case
    path = str(suite / name)
    divers = suite / "divers"
    code, stdout, _, parse_seconds = run_once([str(binary), "--parse-only", path], PARSE_TIMEOUT, divers, wrap)
    parse, parse_detail = parse_stage(code, stdout, vocab)
    code, stdout, stderr, seconds = run_once([str(binary), "--json-summary", path], EXEC_TIMEOUT, divers, wrap)
    row = execute_stage(code, stdout, stderr, vocab)
    source = (suite / name).read_bytes().decode("latin-1")
    row.update(group=group, file=name, sha256=digest, parse_only=parse, parse_detail=parse_detail,
               parse_seconds=parse_seconds, execute_seconds=seconds, oracle_cast3m=ORACLE,
               referenced=referenced_names(source, vocab.names),
               has_erre=bool(re.search(r"(?mi)^(?!\*)[^'\n]*\bERRE\b", source)))
    return row


def probe_implemented(names, binary, divers, wrap=sandbox):
    """The catalogued names the binary knows, asked to the binary itself."""
    def known(name):
        with tempfile.TemporaryDirectory(prefix="c3m-probe-") as directory:
            script = Path(directory) / "probe.dgibi"
            script.write_text(f"{name} ;\n", encoding="ascii")
            _, stdout, _, _ = run_once([str(binary), "--json-summary", str(script)], EXEC_TIMEOUT,
                                       divers, wrap)
        report = summary_line(stdout)
        if report is None:
            return False
        error = report["error"]
        return error is None or not (error["kind"] == "OPERATEUR INCONNU"
                                     or "operateur Cast3M non disponible" in error["message"]
                                     or error["kind"] == "SYNTAXE" and "caractere" in error["message"])
    ordered = sorted(names)
    with concurrent.futures.ThreadPoolExecutor(8) as pool:
        return frozenset(n for n, ok in zip(ordered, pool.map(known, ordered)) if ok)


# Aggregation ------------------------------------------------------------

def ranked(counter, limit=None):
    return [{"name": k, "scripts": v} for k, v in sorted(counter.items(), key=lambda kv: (-kv[1], kv[0]))[:limit]]


def static_ranked(counter, words):
    """`engine_word` marks names our sources already spell, typically because
    Gibiane also uses them as keywords: their count overstates the operator."""
    return [dict(entry, engine_word=entry["name"] in words) for entry in ranked(counter)]


def taxonomy(rows, implemented, words):
    failures = collections.defaultdict(collections.Counter)
    parse = collections.Counter()
    blockers = collections.Counter()
    references = collections.Counter()
    only = collections.Counter()
    for row in rows:
        if row["category"]:
            failures[row["category"]][row["detail"]] += 1
            blockers[f"{row['category']} | {row['detail']}"] += 1
        if row["parse_only"] != "PASS":
            parse[f"{row['parse_only']} | {row['parse_detail']}"] += 1
        missing = row["referenced"] - implemented
        references.update(missing)
        if len(missing) == 1:
            only.update(missing)
    return {
        "note": "first_failure counts the error that stopped each execution. static_* counts words "
                "naming a catalogued operator the binary does not know: a heuristic, not a run.",
        "categories": {c: sum(d.values()) for c, d in sorted(failures.items())},
        "first_failure": {c: ranked(d) for c, d in sorted(failures.items())},
        "first_failure_blockers": ranked(blockers),
        "parse_only_failures": ranked(parse),
        "static_missing_references": static_ranked(references, words),
        "static_only_missing_reference": static_ranked(only, words),
    }


def totals(rows):
    out = {"stage1_inventoried": len(rows)}
    for stage, key in (("stage2_parse_only", "parse_only"), ("stage3_execute", "execute"),
                       ("stage4_internal_check", "internal_check"), ("stage5_oracle_cast3m", "oracle_cast3m")):
        out[stage] = dict(sorted(collections.Counter(r[key] for r in rows).items()))
    return out


COLUMNS = ("file", "sha256", "parse_only", "parse_detail", "parse_seconds", "execute", "exit_code",
           "execute_seconds", "internal_check", "oracle_cast3m", "category", "detail", "line",
           "warnings", "fin_reached", "has_erre", "missing_references")


def tsv(rows, implemented):
    lines = ["\t".join(COLUMNS)]
    for row in rows:
        cells = dict(row, missing_references=",".join(sorted(row["referenced"] - implemented)),
                     parse_seconds=f"{row['parse_seconds']:.3f}",
                     execute_seconds=f"{row['execute_seconds']:.3f}",
                     exit_code="" if row["exit_code"] is None else row["exit_code"])
        lines.append("\t".join(re.sub(r"\s+", " ", str(cells[c])) for c in COLUMNS))
    return "\n".join(lines) + "\n"


def highlights(rows):
    wanted = {f"dgibi/{n}.dgibi" for n in HIGHLIGHTS}
    keys = ("file", "parse_only", "execute", "internal_check", "oracle_cast3m", "category", "detail", "line")
    return [{k: r[k] for k in keys} for r in rows
            if r["file"] in wanted or r["group"] == "verification_Cast3M"]


def git(*args):
    return subprocess.run(["git", "-C", str(ROOT), *args], capture_output=True, text=True, check=True).stdout.strip()


def build():
    env = dict(os.environ, CARGO_INCREMENTAL="0", CARGO_BUILD_JOBS="2")
    subprocess.run(["cargo", "build", "--release", "--locked"], cwd=ROOT, env=env, check=True)
    return ROOT / "target" / "release" / "gibiane"


def leaked_lines(suite, cases, documents, minimum=16):
    """Count script lines of `minimum` characters or more found in our documents."""
    text = "\n".join(Path(d).read_text(encoding="utf-8") for d in documents)
    squeezed = " ".join(text.split())
    hits = 0
    for _, name, _ in cases:
        for line in (suite / name).read_bytes().decode("latin-1").splitlines():
            line = " ".join(line.split())
            if len(line) >= minimum and re.search(r"[;=']", line) and line in squeezed:
                hits += 1
    return hits


PROVENANCE = """# Provenance: Cast3M 2026 black-box campaign

- Command: `python3 -B scripts/run_cast3m_2026_blackbox.py --jobs {jobs}{options}`
- Run date (UTC): {date}
- Engine sources: `{commit}` (`git diff {commit} -- crates Cargo.toml Cargo.lock` empty)
- Binary SHA-256: `{binary}`
- Archive SHA-256 (from `inventory.json`): `{archive}`
- Suite: external, local, read-only. No file of it, and no excerpt, is in this directory.
- Host: {host}
- Isolation: one new temporary directory per run, removed after it; `bwrap` with no network
  and a read-only file system outside that directory; `CASTEM_DIVERS` points to the external
  `divers/` (the engine does not read this variable).
- Limits: parse {parse:g} s, execution {execute:g} s wall time, {memory} GiB address space,
  {output} MiB per output stream, engine default `--max-steps`.
- Execution passes `--json-summary` to read the error kind, operator and line. The message is
  reduced to our own format string before it is written.
- Timings are single wall-clock measurements under {jobs} workers. They are not a benchmark,
  and a case near a time limit can change category on a rerun.
- Stage 5: **BLOCKED, 0/{cases}**. The distributed Cast3M binary is Mach-O arm64 and does not
  run here. Nothing in this directory shows agreement with Cast3M.

Verify from the repository root: `sha256sum -c {out}/SHA256SUMS`
"""


def check_destination(out, archive):
    """`out` resolved, refused when it is in the benchmark store or the archive."""
    target = out.resolve()
    for root in (BENCHMARK, archive):
        if target.is_relative_to(root.resolve()):
            raise SuiteError(f"--out {target} is inside the read-only {root.resolve()}")
    return target


def check_outputs(out, archive, baseline=None):
    """Refuse every planned output path that is a symlink, a directory, or lies
    in the benchmark store, the archive or the pinned evidence baseline."""
    roots = [root.resolve() for root in (BENCHMARK, archive)]
    if baseline is not None:
        roots.append(Path(baseline).resolve())
    for name in OUTPUT_FILES:
        path = out / name
        if path.is_symlink() or path.is_dir():
            raise SuiteError(f"output file {path} is a symlink or directory")
        target = path.resolve()
        for root in roots:
            if target.is_relative_to(root):
                raise SuiteError(f"output file {path} resolves inside the read-only {root}")


def write_output(path, data):
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC | os.O_NOFOLLOW, 0o644)
    with os.fdopen(fd, "wb") as stream:
        stream.write(data)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--jobs", type=int, default=3, choices=range(1, 5))
    parser.add_argument("--out", type=Path, default=EVIDENCE)
    parser.add_argument("--binary", type=Path, help="release build of HEAD to measure instead of the pinned one")
    parser.add_argument("--audit", nargs="*", type=Path, metavar="DOC",
                        help="only check that no script line is in the evidence or in DOC")
    parser.add_argument("--archive", type=Path, default=SUITE, help="extracted suite, read-only")
    args = parser.parse_args(argv)
    baseline_root = EVIDENCE.resolve()
    try:
        args.out = check_destination(args.out, args.archive)
        if args.binary and args.out.is_relative_to(baseline_root):
            raise SuiteError(f"--binary needs another --out than the {ENGINE_COMMIT} evidence")
        suite = args.archive.resolve()
        if args.audit is None:
            check_outputs(args.out, suite, baseline_root if args.binary else None)
    except SuiteError as refusal:
        parser.error(str(refusal))
    cases, meta = inventory(suite)

    if args.audit is not None:
        documents = sorted(args.out.iterdir()) + args.audit
        hits = leaked_lines(suite, cases, documents)
        print(f"{hits} script lines found in {len(documents)} documents")
        return 1 if hits else 0

    commit, expected = ENGINE_COMMIT, BINARY_SHA256
    if args.binary:
        commit, expected = git("rev-parse", "--short=7", "HEAD"), sha256(args.binary)
    if git("diff", commit, "--", "crates", "Cargo.toml", "Cargo.lock"):
        raise SuiteError(f"engine sources differ from {commit}")
    built = build()
    if sha256(built) != expected:
        raise SuiteError(f"binary hash {sha256(built)} is not {expected}")

    with tempfile.TemporaryDirectory(prefix="c3m-bin-") as directory:
        # A private copy: a rebuild in the worktree cannot change it mid-run.
        binary = Path(directory) / "gibiane"
        shutil.copy2(built, binary)
        names = catalogue(suite)
        divers = frozenset(p.name for p in (suite / "divers").rglob("*") if p.is_file())
        templates, words = engine_templates()
        vocab = Vocabulary(names, templates, words, divers)
        implemented = probe_implemented(names, binary, suite / "divers")
        with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
            rows = []
            for row in pool.map(lambda c: run_case(c, suite, binary, vocab), cases):
                rows.append(row)
                if len(rows) % 100 == 0:
                    print(f"{len(rows)}/{len(cases)}", flush=True)

    groups = {g: [r for r in rows if r["group"] == g] for g in EXPECTED}
    prefix = args.out.relative_to(ROOT) if args.out.is_relative_to(ROOT) else args.out
    args.out.mkdir(parents=True, exist_ok=True)
    summary = {
        "campaign": "cast3m-2026-blackbox",
        "engine_commit": commit,
        "binary_sha256": expected,
        "archive_sha256": meta["sha256"],
        "suite_sha256sums_sha256": sha256(suite / "SHA256SUMS"),
        "limits": {"jobs": args.jobs, "parse_timeout_s": PARSE_TIMEOUT, "execute_timeout_s": EXEC_TIMEOUT,
                   "address_space_bytes": MEMORY_LIMIT, "output_bytes": OUTPUT_LIMIT},
        "catalogue": {"notice_names": len(names), "known_to_binary": len(implemented)},
        "groups": {g: totals(r) for g, r in groups.items()},
        "all": totals(rows),
        "oracle": {"status": ORACLE, "compared": 0, "of": len(rows)},
        "highlights": highlights(rows),
    }
    files = {
        "summary.json": json.dumps(summary, indent=1) + "\n",
        "taxonomy.json": json.dumps(taxonomy(rows, implemented, words), indent=1) + "\n",
        "dgibi_results.tsv": tsv(groups["dgibi"], implemented),
        "verification_results.tsv": tsv(groups["verification_Cast3M"], implemented),
        "PROVENANCE.md": PROVENANCE.format(
            jobs=args.jobs, date=time.strftime("%Y-%m-%d %H:%M", time.gmtime()), commit=commit,
            binary=expected, out=prefix,
            options=f" --binary {args.binary} --out {prefix}" if args.binary else "",
            archive=meta["sha256"], cases=len(rows),
            host=f"{platform.system()} {platform.release()} {platform.machine()}",
            parse=PARSE_TIMEOUT, execute=EXEC_TIMEOUT, memory=MEMORY_LIMIT // 1024**3,
            output=OUTPUT_LIMIT // 1024**2),
    }
    try:
        check_outputs(args.out, suite, baseline_root if args.binary else None)
    except SuiteError as refusal:
        parser.error(str(refusal))
    args.out.mkdir(parents=True, exist_ok=True)
    contents = {name: text.encode("utf-8") for name, text in files.items()}
    contents["SHA256SUMS"] = "".join(
        f"{hashlib.sha256(contents[n]).hexdigest()}  {prefix / n}\n" for n in sorted(files)
    ).encode("utf-8")
    for name in OUTPUT_FILES:
        write_output(args.out / name, contents[name])
    print(json.dumps(summary["groups"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())

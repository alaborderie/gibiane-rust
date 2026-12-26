"""Emulated Cast3M 2026.0 ARM64 oracle, run through the local VM launcher.

Used only by `compare.py --oracle-mode arm64-vm`. See
docs/cast3m-arm64-vm-oracle.md. Anything this module cannot read without doubt
is refused, and it records no timing: emulation is not comparable with a native
run. Raw listings stay outside the repository; results carry numbers, error
codes, the log's name under RAW_DIR and its SHA256, never listing text.
"""
import contextlib
import fcntl
import hashlib
import json
import os
import pwd
import re
import signal
import subprocess
import sys
import tempfile
from pathlib import Path

from parse_output import (END_MARKER, PANIC_MARKERS, find_errors,
                          parse_output)

REPO = Path(__file__).resolve().parent.parent
# Taken from the account, not from $HOME.
HOME = Path(pwd.getpwuid(os.getuid()).pw_dir)
LAUNCHER = HOME / ".local/bin/cast3m-mac-arm64"
VM_DIR = HOME / ".local/share/cast3m-arm64-vm"
BENCH = HOME / ".local/share/gibiane-benchmark"
LOCK = BENCH / "install.lock"
RAW_DIR = BENCH / "runs-rust" / "arm64-vm"
VERSION = "2026.0 macOS ARM64, emulated (QEMU + Darling)"
# Everything the launcher executes or boots. A directory is hashed as a tree.
PINS = {
    "launcher": "02d477cc081cb6c5724588f7e51a28ea97b3f85a523870942ee6a19a6c28b568",
    "base.cpio": "cdf06db269f8deecad3827c1601d5ce7ed52f313e796c8ba4761c42cf4cacebd",
    "guest.img": "bc264f214896d7c0b011e2743f641e118bbefb84ce51a66528a7fa0053d3851f",
    "init": "7de110c040be26deaeee3a0aca6419d3314b015c84ca8227446063c00c4f73f3",
    "linux": "0c57da85c644612106cba32d3528151c73b752ad72eb0f20b898f677406e5e65",
    "qemu-system-aarch64":
        "93e5fe433083b02c1b894c77c22ee200d02428a5d11ddf3cb534abb465ff03d4",
    "lib": "5e7c583721ae360f076931382116820a7c7be689c571237d48da2dd003f6735d",
    "qemu": "db6264eb630c48b267fae8e991d3f72c15246f43b35c3d078591e78b838556de",
}
# The launcher itself stops the guest after 600 s; the margin covers its copy
# of the initrd and its `--kill-after`.
GUEST_TIMEOUT = 600
TIMEOUT = GUEST_TIMEOUT + 60
# The value of --oracle-cmd's slot when this module is the oracle.
ORACLE = object()
# Status of a run where Cast3M reported an error, then executed the rest of
# the program up to its end marker. It is neither a success nor a rejection.
CONTINUED = "cast3m_error_continued"

_ECHO = re.compile(r"\s*\$(\s|$)")
_EXIT = re.compile(r"CAST3M_EXIT=([0-9]{1,9})")
# Any line naming a launcher marker, well formed or not.
_LAUNCHER_LIKE = re.compile(r"CAST3M_(?:START|EXIT)", re.I)
_LEVEL = re.compile(r"\s*\*+\s+Arret du programme Cast3M\. "
                    r"Niveau d'erreur:\s*(\d{1,9})\s+\*+\s*")
# The one grammar of an error header. Its number has 1 to 5 digits, ended by a
# space, a star or the line. Any other numbered header refuses the run.
_HEADER = r"\*{3,}\s*(?:ERREUR|ERROR)\s+"
_NUMBERED = re.compile(_HEADER + r"[-+]?\d", re.I)
_CODE = re.compile(_HEADER + r"(\d{1,5})(?![^\s*])", re.I)
# A whole diagnostic header, as opposed to any line that mentions an error.
_DIAGNOSTIC = re.compile(r"\s*" + _CODE.pattern + r"\s*\*{3,}(?:\s.*)?", re.I)
# Any line that may report a STOP, and the only form that is read.
_STOP_LIKE = re.compile(r"(?<![a-z])(?:ERROR)?STOP(?![a-z])|STOP\s*[-+]?\d",
                        re.I)
_STOP = re.compile(r"[ \t]*STOP[ \t]+([0-9]{1,9})[ \t]*")
_FPE = re.compile(r"floating-point exceptions are signalling:(.*)")
_IEEE_FLAGS = {f"IEEE_{name}" for name in (
    "INVALID_FLAG", "DIVIDE_BY_ZERO", "OVERFLOW_FLAG", "UNDERFLOW_FLAG",
    "DENORMAL")}
_GBM = re.compile(r"\s*GBM(?:\s+([A-Za-z0-9_]+)\s*=|_END\b|\b)")
_SOURCE_METRIC = re.compile(rb"GBM\s+([A-Za-z0-9_]+)\s*=")
# Signs that a program or the guest died, compared in lower case.
_CRASHES = tuple(m.decode() for m in PANIC_MARKERS) + (
    "segmentation fault", "sigsegv", "sigabrt", "abort trap", "bus error",
    "illegal instruction", "program received signal", "fortran runtime error",
    "forrtl: severe", "kernel panic", "disk failure")
# An absolute path, up to its last component.
_FOLDER = re.compile(r"(?<![\w.~/>])/(?:[^\s'\"/]+/)+")


def file_sha(path):
    with open(path, "rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def tree_sha(root):
    """Digest of everything below `root`: folders, files and links.

    A link counts by its own target text and must resolve inside `root`, so
    the file or folder it names is in the digest too. Anything that cannot be
    read, or is neither a file, a folder nor a link, raises OSError.
    """
    root = os.path.realpath(os.fsencode(root), strict=True)
    entries = []

    def visit(folder):
        with os.scandir(folder) as found:
            for entry in found:
                if entry.is_symlink():
                    target = os.path.realpath(entry.path, strict=True)
                    if not target.startswith(root + b"/"):
                        raise OSError("a link leaves the pinned folder")
                    kind, value = b"link", os.readlink(entry.path)
                elif entry.is_dir():
                    kind, value = b"dir", b""
                    visit(entry.path)
                elif entry.is_file():
                    kind, value = b"file", file_sha(entry.path).encode()
                else:
                    raise OSError("special file in a pinned folder")
                entries.append(
                    (os.path.relpath(entry.path, root), kind, value))

    visit(root)
    if not entries:
        raise OSError("empty pinned folder")
    total = hashlib.sha256()
    for entry in sorted(entries):
        total.update(b"\0".join(entry) + b"\0")
    return total.hexdigest()


def install_problem():
    """Why the local installation is not the pinned one, or None."""
    for name, want in PINS.items():
        path = LAUNCHER if name == "launcher" else VM_DIR / name
        if path.is_symlink():
            return f"pinned entry replaced by a link: {name}"
        try:
            got = tree_sha(path) if path.is_dir() else file_sha(path)
        except OSError as exc:
            return f"cannot fingerprint {name}: {exc.strerror or exc}"
        if got != want:
            return f"fingerprint differs from the pinned one: {name}"
    return None


def _committed(path):
    """The bytes of a repository file at HEAD, or None."""
    env = {k: v for k, v in os.environ.items() if not k.startswith("GIT_")}
    blob = subprocess.run(
        ["git", "-C", str(REPO), "show",
         f"HEAD:{path.relative_to(REPO).as_posix()}"],
        capture_output=True, env=env)
    return None if blob.returncode else blob.stdout


def manifest_problem(manifest_file, data):
    """Why this manifest's cases and tolerances cannot be trusted, or None."""
    path = Path(manifest_file).resolve()
    corpus = REPO / "corpus"
    if path.name != "manifest.json" or path.parent.parent != corpus:
        return "the manifest must be a corpus/<set>/manifest.json"
    if _committed(path) != data:
        return "the manifest is not the version committed at HEAD"
    return None


def case_problem(case_file, case):
    """Why this case may not run, or None.

    Only an original .dgibi program listed by the committed manifest of its
    corpus set, with the very entry (tolerances included) of that manifest.
    """
    path, corpus = Path(case_file).resolve(), REPO / "corpus"
    if not path.is_relative_to(corpus):
        return "only committed cases under corpus/ may run in the VM"
    if path.suffix != ".dgibi":
        return "only .dgibi programs may run in the VM"
    folder = corpus / path.relative_to(corpus).parts[0]
    listed = folder.is_dir() and _committed(folder / "manifest.json")
    if not listed or not any(
            entry == case and folder / entry["path"] == path
            for entry in json.loads(listed).get("cases", [])
            if "path" in entry):
        return "the committed manifest of this corpus set lists no such case"
    blob = _committed(path)
    if blob is None or hashlib.sha256(blob).hexdigest() != case["sha256"]:
        return "input is not the version committed at HEAD"
    return None


def publishable(value):
    """`value` with every string free of absolute folders."""
    if isinstance(value, dict):
        return {k: publishable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [publishable(v) for v in value]
    if not isinstance(value, str):
        return value
    for folder, name in ((REPO, "."), (HOME, "~")):
        value = re.sub(re.escape(str(folder)) + r"(?![\w.-])", name, value)
    return _FOLDER.sub("<path>/", value)


def metric_names(case, source):
    """The metric names a run may report: public, from the committed case."""
    return {*case.get("references", {}),
            *(n.decode().lower() for n in _SOURCE_METRIC.findall(source))}


def _read_metrics(plain, first, last, names):
    """Read the GBM lines; return (metrics, completed, problems).

    Every line must sit between `first` and `last`, metrics before the end
    marker, each once. Problems never quote the listing.
    """
    metrics, problems, seen = {}, [], {}
    for i, line in plain:
        marker = _GBM.match(line)
        if not marker:
            continue
        label = marker[1].lower() if marker[1] else marker[0].strip()
        if label == "GBM":
            problems.append("ambiguous marker GBM")
            continue
        if label != END_MARKER and label not in names:
            problems.append("marker of a metric the case does not declare")
            continue
        seen[label] = seen.get(label, 0) + 1
        if not first < i < last:
            problems.append(f"marker {label} outside the listing")
        elif label == END_MARKER:
            if line.strip() != END_MARKER:
                problems.append(f"ambiguous marker {label}")
        else:
            if END_MARKER in seen:
                problems.append(f"marker {label} after the end marker")
            value = parse_output(line)["metrics"].get(label)
            if value is None:
                problems.append(f"unreadable value for {label}")
            else:
                metrics[label] = value
    problems += [f"ambiguous marker {k}: printed {n} times"
                 for k, n in seen.items() if n > 1]
    return metrics, END_MARKER in seen, problems


def _marker(line):
    """Whether a line has the shape of a line the harness reads as structure."""
    return bool(_LAUNCHER_LIKE.search(line) or _LEVEL.fullmatch(line)
                or _GBM.match(line))


def _stop_doubts(plain, err_lines, ends, exits):
    """Why the STOP lines of the two streams cannot be trusted.

    At most one line of both streams may look like a STOP. It must read
    `STOP N`, with 1 to 9 digits equal to the exit code, and on stdout stand
    between the end banner and the exit marker.
    """
    on_out = [(i, line) for i, line in plain if _STOP_LIKE.search(line)]
    lines = [line for _, line in on_out]
    lines += [line for line in err_lines if _STOP_LIKE.search(line)]
    read = [m for line in lines if (m := _STOP.fullmatch(line))]
    doubts = []
    if len(read) < len(lines):
        doubts.append("unrecognized STOP line")
    if len(lines) > 1:
        doubts.append("STOP line repeated")
    if len(exits) == 1 and any(int(m[1]) != exits[0][1] for m in read):
        doubts.append("STOP code and exit code disagree")
    if len(ends) == len(exits) == 1 and any(
            not ends[0][0] < i < exits[0][0] for i, _ in on_out):
        doubts.append("STOP line out of order")
    return doubts


def _continuation_doubts(plain, failed, code):
    """Why a complete listing with an error does not prove a continuation.

    `failed` holds the error lines. All must come before the end marker, and
    one must be a numbered Cast3M diagnostic: only then was the marker
    executed after an established error. The process must have reported the
    failure with an ordinary exit code, the same everywhere it is printed.
    """
    doubts = []
    marker = next(i for i, line in plain
                  if (m := _GBM.match(line)) and m[0].strip() == END_MARKER)
    if any(i >= marker for i, _ in failed):
        doubts.append("error line after the end marker")
    if not any(i < marker and (m := _DIAGNOSTIC.fullmatch(line)) and int(m[1])
               for i, line in failed):
        doubts.append("no numbered diagnostic before the end marker")
    if code is not None and (not 1 <= code <= 125 or code == 101):
        doubts.append(f"exit code {code} is not that of a reported error")
    return doubts


def read_run(out, err, wrapper_code, timed_out, names):
    """Judge one launcher run from its two streams and exit code.

    Both streams must agree. The listing is stdout: stderr may hold no marker
    and no error line. `_stop_doubts` says which STOP line either may hold.
    A line that names a launcher marker must be exactly that marker: no
    padding, sign or other text.

    A listing goes: start marker, output (metrics, then the end marker), end
    banner, exit marker. Only three shapes are conclusive. "ok" has level 0,
    exit 0 and no error line. "cast3m_error" has a non-zero level and an error
    line inside the listing, and never reached the end marker. CONTINUED has
    the same error, established before an end marker that was still reached;
    no case accepts it. A metric after an error without the end marker does not
    say whether the program stopped or went on. Every other run is "crash" (it
    crashed or cannot be trusted) or "timeout", which no case accepts either,
    negative or not.
    """
    # Only newlines end a line: other control characters may sit in an echo.
    lines, err_lines = ([line.rstrip("\r") for line in
                         stream.decode("latin-1").split("\n")]
                        for stream in (out, err))
    plain = [(i, line) for i, line in enumerate(lines) if not _ECHO.match(line)]
    starts = [i for i, line in plain if line == "CAST3M_START"]
    exits = [(i, int(m[1])) for i, line in plain
             if (m := _EXIT.fullmatch(line))]
    ends = [(i, int(m[1])) for i, line in plain
            if (m := _LEVEL.fullmatch(line))]

    unreliable = []
    for what, found in (("start marker", starts), ("exit marker", exits),
                        ("end banner", ends)):
        if len(found) != 1:
            unreliable.append(f"{what} {'missing' if not found else 'repeated'}")
    if sum(bool(_LAUNCHER_LIKE.search(line)) for _, line in plain) != len(
            starts) + len(exits):
        unreliable.append("malformed launcher marker")
    code = exits[0][1] if len(exits) == 1 else None
    level = ends[0][1] if len(ends) == 1 else None
    if not unreliable:
        if not starts[0] < ends[0][0] < exits[0][0]:
            unreliable.append("markers out of order")
        # The launcher turns exit 0 with a non-zero error level into 70.
        expected = 70 if code == 0 and level != 0 else code
        if wrapper_code != expected:
            unreliable.append(f"launcher exit {wrapper_code} does not match "
                              f"Cast3M exit {code}")

    first = starts[0] if starts else len(lines)
    last = ends[0][0] if ends else len(lines)
    metrics, completed, problems = _read_metrics(plain, first, last, names)

    # An echoed source line is never a diagnostic, wherever it is.
    failed = [(i, line) for i, line in plain if find_errors(line, stdout=True)]
    errors = [line for i, line in failed if first < i < last]
    if len(errors) < len(failed) or find_errors("\n".join(err_lines)):
        unreliable.append("error line outside the listing")
    if any(map(_marker, err_lines)):
        unreliable.append("listing marker on stderr")
    unreliable += _stop_doubts(plain, err_lines, ends, exits)
    if any(len(_NUMBERED.findall(line)) != len(_CODE.findall(line))
           for _, line in failed):
        unreliable.append("error number outside the grammar")
    if failed and not completed and any(
            i >= failed[0][0] and _GBM.match(line) for i, line in plain):
        unreliable.append("metric after an error, without the end marker")
    panicked = any(sign in line.lower() for sign in _CRASHES
                   for line in [*(line for _, line in plain), *err_lines])
    if panicked:
        unreliable.append("crash message in the output")
    codes = sorted({int(n) for line in errors for n in _CODE.findall(line)})
    continued = bool(level and errors and completed)
    if level is not None:
        if bool(level) != bool(errors):
            unreliable.append("error level and error lines disagree")
        elif not level and code:
            unreliable.append("exit code without a Cast3M error")
        elif continued:
            unreliable += _continuation_doubts(plain, failed, code)

    business = []
    if level:
        business.append(f"Cast3M error level {level}")
    if errors:
        business.append(f"{len(errors)} Cast3M error line(s), "
                        f"codes {codes or 'unknown'}")
    flags = {flag for line in [*(line for _, line in plain), *err_lines]
             if (m := _FPE.search(line))
             for flag in re.findall(r"IEEE_\w+", m[1])}
    warnings = sorted({f if f in _IEEE_FLAGS else "IEEE_UNKNOWN"
                       for f in flags})

    reasons = [f"timeout after {GUEST_TIMEOUT}s"] if timed_out else []
    reasons += [f"unreliable run: {r}" for r in unreliable] + business
    if continued and not (timed_out or unreliable or problems):
        reasons.append("execution continued to the end marker after the error")
    if code:
        reasons.append(f"Cast3M exit code {code}")
    if not completed:
        reasons.append("end marker missing")
    reasons += problems
    status = ("timeout" if timed_out else "crash" if unreliable or problems
              else CONTINUED if continued
              else "cast3m_error" if business else "ok")
    return {"ok": not reasons, "reason": "; ".join(reasons), "status": status,
            "exit_code": wrapper_code if code is None else code,
            "wrapper_exit_code": wrapper_code, "error_level": level,
            "cast3m_error_codes": codes, "errors": business,
            "business_error": bool(business), "metrics": metrics,
            "problems": problems, "completed": completed,
            "warnings": warnings, "timed_out": timed_out,
            "panicked": panicked}


def _kill_session(leader, number):
    """Signal every process of the launcher's session.

    `timeout` moves to its own process group, so a group kill would miss QEMU.
    """
    for entry in os.listdir("/proc"):
        if not entry.isdigit():
            continue
        try:
            stat = Path(f"/proc/{entry}/stat").read_bytes()
            if int(stat.rpartition(b")")[2].split()[3]) == leader:
                os.kill(int(entry), number)
        except (OSError, ValueError, IndexError):
            pass


def _launch(case, tmp, lock_fd):
    env = {"HOME": str(HOME), "PATH": "/usr/bin:/bin", "TMPDIR": str(tmp),
           "LANG": "C"}
    # The lock descriptor is inherited: it stays held while any VM process
    # lives, even if this harness is killed.
    proc = subprocess.Popen(
        [str(LAUNCHER), str(case)], cwd=tmp, env=env, stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, start_new_session=True,
        pass_fds=(lock_fd,))
    try:
        try:
            out, err = proc.communicate(timeout=TIMEOUT)
            timed_out = proc.returncode == 124
        except subprocess.TimeoutExpired:
            timed_out = True
            _kill_session(proc.pid, signal.SIGTERM)
            try:
                out, err = proc.communicate(timeout=10)
            except subprocess.TimeoutExpired:
                _kill_session(proc.pid, signal.SIGKILL)
                out, err = proc.communicate()
    finally:
        if proc.poll() is None:
            _kill_session(proc.pid, signal.SIGKILL)
    return out, err, proc.returncode, timed_out


@contextlib.contextmanager
def _locked():
    """The lock shared with the oracle install: one VM at a time."""
    LOCK.parent.mkdir(parents=True, exist_ok=True)
    with open(LOCK, "a") as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            print("waiting for the shared VM lock", file=sys.stderr)
            fcntl.flock(handle, fcntl.LOCK_EX)
        yield handle.fileno()


def _blocked(reason):
    return {"ok": False, "blocked": True, "status": "blocked",
            "reason": reason, "metrics": {}}


def run(case_file, case):
    """Run one committed case in a disposable guest and judge the result."""
    expected_sha = case.get("sha256")
    refused = case_problem(case_file, case)
    if refused:
        return _blocked(refused)
    with _locked() as lock_fd:
        wrong = install_problem()
        if wrong:
            return _blocked(wrong)
        with tempfile.TemporaryDirectory(prefix="gbm-vm-") as work:
            copy = Path(work) / Path(case_file).name
            source = Path(case_file).read_bytes()
            copy.write_bytes(source)
            if hashlib.sha256(source).hexdigest() != expected_sha:
                return {"ok": False, "reason": "input file modified",
                        "status": "crash", "modified": True, "metrics": {}}
            try:
                out, err, code, timed_out = _launch(copy, work, lock_fd)
            except OSError as exc:
                return {"ok": False, "reason": f"cannot start: {exc.strerror}",
                        "status": "crash", "metrics": {}}
            try:
                modified = file_sha(copy) != expected_sha
            except OSError:
                modified = True
    RAW_DIR.mkdir(mode=0o700, parents=True, exist_ok=True)
    raw = Path(tempfile.mkdtemp(prefix=Path(case_file).stem + "-", dir=RAW_DIR))
    result = read_run(out, err, code, timed_out,
                      metric_names(case, source))
    for stream, data in (("stdout", out), ("stderr", err)):
        (raw / f"{stream}.log").write_bytes(data)
        result[f"{stream}_log"] = f"{raw.name}/{stream}.log"
        result[f"{stream}_sha256"] = hashlib.sha256(data).hexdigest()
    if modified:
        result.update(ok=False, reason="; ".join(
            filter(None, (result["reason"], "input file modified"))))
        if result["status"] == CONTINUED:
            result["status"] = "crash"  # not established for this input
    result.update(modified=modified, input_sha256=expected_sha,
                  oracle_verified=True, oracle_version=VERSION, emulated=True,
                  command=[LAUNCHER.name])
    return result

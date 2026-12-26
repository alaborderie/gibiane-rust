"""Parse Cast3M / gibiane listings: labelled metrics and business errors.

Error detection is independent of the process exit code: Cast3M commonly
exits 0 after a failed computation.
"""
import math
import re

END_MARKER = "GBM_END"
PANIC_MARKERS = (b"panicked at", b"fatal runtime error")

# Anchored at line start so an echoed `'MESS' 'GBM x ='` source line is not
# mistaken for output.
_METRIC = re.compile(r"^\s*GBM\s+([A-Za-z0-9_]+)\s*=\s*(\S+)\s*$", re.M)
_END = re.compile(rf"^\s*{END_MARKER}\s*$", re.M)
_NUMBER = re.compile(
    r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:(?:[EeDd][+-]?|[+-])\d+)?$")
# The first three mirror ERRORS in scripts/run_cast3m_oracle.sh. The last one
# is stricter than the runner: any upper-case ERREUR in a line counts, except
# in the two stdout shapes below.
_ERRORS = (
    re.compile(r"\*{3,}\s*(?:ERREUR|ERROR)\b|^\s*(?:ERREUR|ERROR)\b", re.I),
    re.compile(r"ARRET\s+ANORMAL", re.I),
    re.compile(r"ABNORMAL\s+(?:STOP|TERMINATION)", re.I),
    re.compile(r"(?<![A-Za-z])ERREUR"),
)
# A MESS printing a quantity named ERREUR, and the echo of a quoted ERREUR
# literal. Both are recognised on stdout only. MEASURE mirrors the runner.
_REAL = r"[+-]?\d+\.\d*E[+-]\d{2,3}"
_MEASURE = re.compile(
    rf"[ \t]*ERREUR[ \t]+{_REAL}(?:[ \t]+[A-Z_]+[ \t]+{_REAL})*[ \t]*")
_ECHO = re.compile(r"\s*\$\s")
_QUOTED = re.compile(r"'[^']*'")
# A whole summary line reporting no error. A banner such as
# `***** ERREUR 0` carries an error number, not a count, and never matches.
_ZERO_COUNT = re.compile(
    r"\s*(?:0\s+ERREURS?(?:\(S\))?"
    r"|NOMBRE\s+D'ERREURS?(?:\(S\))?\s*[:=]\s*0)\s*\.?\s*", re.I)


def parse_real(token):
    """Parse a Fortran or C real, or return None.

    Accepts D exponents and the `0.1234-101` form Fortran uses when the
    exponent needs three digits.
    """
    if not _NUMBER.match(token):
        return None
    t = token.replace("D", "E").replace("d", "e")
    if "e" not in t.lower():
        t = re.sub(r"(?<=[\d.])([+-]\d+)$", r"E\1", t)
    value = float(t)
    return value if math.isfinite(value) else None


def find_errors(text, stdout=False):
    """The error lines of one stream. Without `stdout`, nothing is excused."""
    found = []
    for line in text.splitlines():
        if _ZERO_COUNT.fullmatch(line):
            continue
        if stdout and _MEASURE.fullmatch(line):
            continue
        if stdout and _ECHO.match(line) \
                and not any(p.search(line) for p in _ERRORS[:-1]):
            line = _QUOTED.sub("''", line)
        if any(p.search(line) for p in _ERRORS):
            found.append(line.strip())
    return found


def parse_output(out, err=""):
    """Return {metrics, problems, completed, errors} for one listing.

    `out` and `err` are its two streams, parsed separately for errors.
    """
    text = f"{out}\n{err}"
    metrics, problems = {}, []
    for name, token in _METRIC.findall(text):
        name = name.lower()
        value = parse_real(token)
        if value is None:
            problems.append(f"unreadable value for {name}: {token!r}")
        elif name in metrics and metrics[name] != value:
            problems.append(f"conflicting values for {name}")
        else:
            metrics[name] = value
    return {
        "metrics": metrics,
        "problems": problems,
        "errors": find_errors(out, stdout=True) + find_errors(err),
        "completed": bool(_END.search(text)),
    }

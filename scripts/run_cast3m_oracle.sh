#!/usr/bin/env bash
# Run one .dgibi file through the real Cast3M oracle in a private temp directory.
set -euo pipefail

ROOT="${GIBIANE_BENCH_ROOT:-$HOME/.local/share/gibiane-benchmark}"

usage() {
  cat >&2 <<'USAGE'
Usage: run_cast3m_oracle.sh [--timeout SEC] [--launcher PATH] [--keep-run-dir] INPUT.dgibi OUTPUT_DIR

OUTPUT_DIR must be absent or empty. It receives result.json, stdout.log,
stderr.log and work/ (files Cast3M created). result.json is also printed; its
stdout_log and stderr_log fields give the listing paths.

Exit: 0 ok, 1 cast3m_error, 2 usage, 3 crash (non-zero exit or signal),
      4 timeout, 77 blocked (no verified oracle).
--launcher skips the manifest and marks the result oracle_verified=false.
USAGE
}

timeout_s=300
launcher=""
keep=0
args=()
while (($#)); do
  case "$1" in
    --timeout) timeout_s="${2:?--timeout needs a value}"; shift 2 ;;
    --launcher) launcher="${2:?--launcher needs a value}"; shift 2 ;;
    --keep-run-dir) keep=1; shift ;;
    -h | --help) usage; exit 0 ;;
    --) shift; args+=("$@"); break ;;
    -*) echo "unknown option: $1" >&2; usage; exit 2 ;;
    *) args+=("$1"); shift ;;
  esac
done
((${#args[@]} == 2)) || { usage; exit 2; }
input="${args[0]}"
out="${args[1]}"
[[ -f "$input" ]] || { echo "input not found: $input" >&2; exit 2; }
[[ "$timeout_s" =~ ^[1-9][0-9]*$ ]] || { echo "--timeout must be a positive integer" >&2; exit 2; }
if [[ -e "$out" ]] && { [[ ! -d "$out" ]] || [[ -n "$(ls -A "$out")" ]]; }; then
  echo "output dir is not empty: $out" >&2
  exit 2
fi
mkdir -p "$out"
out="$(cd "$out" && pwd)"

blocked() {
  jq -n --arg reason "$1" --arg input "$input" \
    '{status:"blocked", reason:$reason, input:$input, exit_code:null, oracle_verified:false}' | tee "$out/result.json"
  exit 77
}

verified=false
version=""
if [[ -z "$launcher" ]]; then
  manifest="$ROOT/oracle-manifest.json"
  [[ -f "$manifest" ]] || blocked "no oracle manifest at $manifest; run scripts/install_cast3m.sh"
  status="$(jq -r '.status // "UNKNOWN"' "$manifest")" || blocked "unreadable manifest: $manifest"
  [[ "$status" == VERIFIED ]] ||
    blocked "oracle manifest status is $status: $(jq -r '.reason // "no reason recorded"' "$manifest")"
  launcher="$(jq -r '.launcher_path' "$manifest")"
  want="$(jq -r '.launcher_sha256' "$manifest")"
  version="$(jq -r '.version' "$manifest")"
  [[ -x "$launcher" ]] || blocked "launcher missing or not executable: $launcher"
  [[ "$(sha256sum "$launcher" | cut -d' ' -f1)" == "$want" ]] ||
    blocked "launcher SHA256 differs from manifest: $launcher"
  # Covers every file of the install, so a swapped solver binary is rejected.
  "$(dirname "${BASH_SOURCE[0]}")/install_cast3m.sh" --verify >/dev/null 2>&1 ||
    blocked "install files differ from manifest or are missing; see install_cast3m.sh --verify"
  verified=true
else
  [[ -x "$launcher" ]] || blocked "launcher missing or not executable: $launcher"
  launcher="$(cd "$(dirname "$launcher")" && pwd)/$(basename "$launcher")"
fi

mkdir -p "$ROOT/runs-rust"
run_dir="$(mktemp -d "$ROOT/runs-rust/run.XXXXXX")"
# shellcheck disable=SC2329  # invoked by the trap
cleanup() { if ((!keep)); then rm -rf -- "$run_dir"; fi; }
trap cleanup EXIT
mkdir "$run_dir/work" "$run_dir/home" "$run_dir/tmp"
name="$(basename "$input")"
cp -- "$input" "$run_dir/work/$name"

rc=0
python3 -I - "$launcher" "$name" "$run_dir" "$out" "$timeout_s" "$verified" "$version" "$input" <<'PY' || rc=$?
import hashlib, json, os, re, shutil, signal, subprocess, sys, threading, time

launcher, name, run_dir, out, timeout_s, verified, version, source = sys.argv[1:9]
work = os.path.join(run_dir, "work")
env = dict(os.environ, HOME=os.path.join(run_dir, "home"), TMPDIR=os.path.join(run_dir, "tmp"))
env.pop("DISPLAY", None)
env.pop("WAYLAND_DISPLAY", None)

# Markers that mean Cast3M reported a failure, whatever its exit code says.
ERRORS = re.compile(
    r"\*{3,}\s*(ERREUR|ERROR)\b|^\s*(ERREUR|ERROR)\b|ARRET\s+ANORMAL|ABNORMAL\s+(STOP|TERMINATION)",
    re.I,
)
# Weaker: the word elsewhere in a line. Reported, never decides the status,
# because user messages and echoed comments can contain it.
MENTIONS = re.compile(r"\bERREUR\b")
# A MESS printing a quantity named ERREUR: the whole line is ERREUR, a real
# with a decimal point and an exponent, then optional LABEL real pairs. An
# error number is a bare integer, so anything else stays an error. Stdout only.
# Mirrored in harness/parse_output.py.
REAL = r"[+-]?\d+\.\d*E[+-]\d{2,3}"
MEASURE = re.compile(rf"[ \t]*ERREUR[ \t]+{REAL}(?:[ \t]+[A-Z_]+[ \t]+{REAL})*[ \t]*")

timed_out = threading.Event()
started = time.monotonic()
exec_error = None
code = sig = rss = None
with open(os.path.join(out, "stdout.log"), "wb") as so, open(os.path.join(out, "stderr.log"), "wb") as se:
    try:
        proc = subprocess.Popen([launcher, name], cwd=work, env=env, stdin=subprocess.DEVNULL,
                                stdout=so, stderr=se, start_new_session=True)
    except OSError as error:
        exec_error = str(error)
    else:
        def kill_group():
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass

        def on_timeout():
            timed_out.set()
            kill_group()

        def on_signal(number, _frame):
            kill_group()
            sys.exit(128 + number)

        for number in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP):
            signal.signal(number, on_signal)
        timer = threading.Timer(int(timeout_s), on_timeout)
        timer.daemon = True
        timer.start()
        _, status, usage = os.wait4(proc.pid, 0)
        timer.cancel()
        kill_group()  # no stragglers outlive the run
        proc.returncode = os.waitstatus_to_exitcode(status)
        code = proc.returncode if proc.returncode >= 0 else None
        sig = -proc.returncode if proc.returncode < 0 else None
        rss = usage.ru_maxrss
wall = time.monotonic() - started

errors, mentions = [], []
for stream in ("stdout", "stderr"):
    with open(os.path.join(out, stream + ".log"), encoding="latin-1") as handle:
        for number, line in enumerate(handle, 1):
            hit = {"stream": stream, "line": number, "text": line.rstrip()[:300]}
            measure = stream == "stdout" and MEASURE.fullmatch(line.rstrip("\n"))
            if ERRORS.search(line) and not measure:
                errors.append(hit)
            elif MENTIONS.search(line):
                mentions.append(hit)

artifacts = []
os.makedirs(os.path.join(out, "work"))
for base, _, files in os.walk(work):
    for file in files:
        path = os.path.join(base, file)
        rel = os.path.relpath(path, work)
        if rel == name or os.path.islink(path) or not os.path.isfile(path):
            continue
        dest = os.path.join(out, "work", rel)
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        shutil.copyfile(path, dest)
        artifacts.append(rel)

if timed_out.is_set():
    state, exit_status = "timeout", 4
elif errors:
    state, exit_status = "cast3m_error", 1
elif exec_error or code != 0:
    state, exit_status = "crash", 3
else:
    state, exit_status = "ok", 0

with open(os.path.join(work, name), "rb") as handle:
    input_sha = hashlib.sha256(handle.read()).hexdigest()
result = {
    "status": state,
    "exit_code": code,
    "signal": sig,
    "timed_out": timed_out.is_set(),
    "exec_error": exec_error,
    "wall_time_s": round(wall, 3),
    "peak_rss_kib": rss,  # largest single process in the tree, not the sum
    "cast3m_errors": errors[:50],
    "cast3m_error_count": len(errors),
    "business_error": bool(errors),
    "stdout_log": os.path.join(out, "stdout.log"),
    "stderr_log": os.path.join(out, "stderr.log"),
    "error_mentions": mentions[:50],
    "oracle_verified": verified == "true",
    "oracle_version": version or None,
    "launcher": launcher,
    "input": source,
    "input_sha256": input_sha,
    "artifacts": sorted(artifacts),
    "run_dir": run_dir,
}
text = json.dumps(result, indent=2, ensure_ascii=False)
with open(os.path.join(out, "result.json"), "w", encoding="utf-8") as handle:
    handle.write(text + "\n")
print(text)
sys.exit(exit_status)
PY
exit "$rc"

#!/usr/bin/env bash
# Run from anywhere. Official oracle runner first on every input, isolated, then
# the Rust release through the unchanged harness, then the field checks.
#
# Usage: run.sh [EVIDENCE_DIR]
# EVIDENCE_DIR is relative to the repository root and must be absent or empty.
# Default: a new directory under target/wave4-fields/. Nothing is deleted.
#
# Exit: 0 PASS, 1 FAIL (any failure or error, even if something is also
# blocked), 2 BLOCKED (no failure, but an oracle is missing).
# A failed step does not stop the steps that do not depend on it.
set -u
here="$(cd "$(dirname "$0")" && pwd)"
cd "$here/../.." || exit 1
rel=corpus/wave4-fields
export PYTHONDONTWRITEBYTECODE=1

if [[ $# -gt 0 ]]; then
  ev="$1"
  if [[ -e "$ev" ]] && { [[ ! -d "$ev" ]] || [[ -n "$(ls -A "$ev")" ]]; }; then
    echo "FAIL evidence directory is not empty: $ev" >&2
    exit 1
  fi
  mkdir -p "$ev" || exit 1
else
  mkdir -p target/wave4-fields || exit 1
  ev="$(mktemp -d "target/wave4-fields/$(date -u +%Y%m%dT%H%M%SZ)-XXXX")" || exit 1
fi
mkdir "$ev/oracle-first" || exit 1

failed=()
blocked=()
fail() { failed+=("$1"); echo "FAIL $1" >&2; }
block() { blocked+=("$1"); }

sha256sum $rel/*.dgibi > "$ev/inputs-before.sha256" || fail "input hashing"
printf 'case\trunner_exit\tstatus\toracle_verified\treason\n' > "$ev/oracle-first.tsv"
for input in $rel/*.dgibi; do
  id="$(basename "$input" .dgibi)"
  scripts/run_cast3m_oracle.sh "$input" "$ev/oracle-first/$id" >/dev/null
  rc=$?
  case $rc in
    0) ;;
    77) block "oracle runner $id" ;;
    *) fail "oracle runner $id exit $rc" ;;
  esac
  printf '%s\t%s\t' "$id" "$rc" >> "$ev/oracle-first.tsv"
  jq -er '[.status, .oracle_verified, .reason // ""] | @tsv' \
    "$ev/oracle-first/$id/result.json" >> "$ev/oracle-first.tsv" || {
    echo >> "$ev/oracle-first.tsv"
    fail "oracle runner $id wrote no result"
  }
done

# Without a fresh build a stale binary would be judged, so skip the engine.
if cargo build --release -j 4; then
  python3 harness/compare.py --manifest $rel/manifest.json \
    --engine-cmd target/release/gibiane --engine-parse-only-flag --parse-only \
    --evidence-dir "$ev/harness" 2>&1 | tee "$ev/harness.log"
  rc=${PIPESTATUS[0]}
  echo "harness_exit=$rc" | tee -a "$ev/harness.log"
  case $rc in
    0) ;;
    2) block "harness" ;;
    *) fail "harness exit $rc" ;;
  esac
  runs=("$ev"/harness/*/)
  if [[ -d "${runs[0]}" ]]; then
    for side in engine oracle; do
      python3 $rel/check_fields.py "${runs[0]}" --side $side > "$ev/fields-$side.log"
      rc=$?
      echo "exit=$rc" >> "$ev/fields-$side.log"
      tail -n 2 "$ev/fields-$side.log"
      # Only the oracle can be legitimately absent. The engine must run.
      case $side:$rc in
        *:0) ;;
        oracle:2) block "oracle fields" ;;
        *) fail "$side fields exit $rc" ;;
      esac
    done
  else
    fail "harness wrote no run directory"
  fi
else
  fail "cargo build"
fi

if sha256sum -c --quiet "$ev/inputs-before.sha256"; then
  echo "inputs unchanged"
else
  fail "inputs changed during the run"
fi

echo "evidence: $ev"
if ((${#failed[@]})); then
  printf 'FAIL %s\n' "${failed[@]}"
  echo "result=FAIL exit=1"
  exit 1
fi
if ((${#blocked[@]})); then
  echo "result=BLOCKED exit=2 (${#blocked[@]} oracle checks without an oracle)"
  exit 2
fi
echo "result=PASS exit=0"

#!/usr/bin/env bash
# The unchanged harness asks the official oracle runner first on each input,
# then the Rust release, one case at a time. collect.py adds the field checks.
#
# Usage: run.sh NEW_EVIDENCE_DIR   (relative to the repository root)
# Exit: 0 PASS, 1 FAIL or error, 2 BLOCKED (no oracle, nothing failed).
set -u
here="$(cd "$(dirname "$0")" && pwd)"
cd "$here/../.." || exit 1
rel=corpus/scaling-analytical
export PYTHONDONTWRITEBYTECODE=1 CARGO_INCREMENTAL=0
ev="${1:?usage: run.sh NEW_EVIDENCE_DIR}"
[[ ! -e "$ev" ]] || { echo "FAIL evidence directory exists: $ev" >&2; exit 1; }
mkdir -p "$ev" target/scaling-analytical || exit 1
work="$(mktemp -d target/scaling-analytical/run-XXXX)" || exit 1

cargo build --release -j 1 || exit 1
# 4 GiB of address space and 120 s per process. Both count as failures.
(
  ulimit -v 4194304 || exit 1
  python3 harness/compare.py --manifest $rel/manifest.json \
    --engine-cmd target/release/gibiane --timeout 120 \
    --evidence-dir "$work"
) > "$ev/harness.log" 2>&1
harness=$?
echo "harness_exit=$harness" >> "$ev/harness.log"
runs=("$work"/*/)
python3 $rel/collect.py "${runs[0]}" "$ev/results.json" | tee "$ev/collect.log"
rc=${PIPESTATUS[0]}
sha256sum target/release/gibiane > "$ev/engine.sha256"
[[ $harness == 1 ]] && rc=1
echo "exit=$rc" | tee -a "$ev/collect.log"
exit "$rc"

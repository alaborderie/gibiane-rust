#!/usr/bin/env bash
# Plumbing tests for the oracle scripts. The "castem99" here is a shell FAKE:
# these tests say nothing about Cast3M behaviour.
set -euo pipefail

repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
install="$repo/scripts/install_cast3m.sh"
run="$repo/scripts/run_cast3m_oracle.sh"
t="$(mktemp -d)"
trap 'rm -rf -- "$t"' EXIT
export GIBIANE_BENCH_ROOT="$t/root" HOME="$t/home"
mkdir -p "$HOME"

fail() { echo "FAIL: $*" >&2; exit 1; }
expect() { # expect CODE cmd...
  local want="$1" rc=0
  shift
  "$@" >"$t/last.log" 2>&1 || rc=$?
  [[ $rc == "$want" ]] || { cat "$t/last.log" >&2; fail "exit $rc, wanted $want: $*"; }
}
field() { jq -r "$2" "$1/result.json"; }

mkdir -p "$t/fake/bin"
cat >"$t/fake/bin/castem99" <<'FAKE'
#!/usr/bin/env bash
case "$(cat "$1")" in
  *ORACLE_OK*) echo " ORACLE_OK" ;;
  *BUSINESS*) echo " ***** ERREUR  11 *****    dans l'operateur X" ;;
  *ABNORMAL*) echo " ARRET ANORMAL" >&2 ;;
  *MENTION*) echo " norme de l ERREUR relative : 1.E-3" ;;
  *CRASH*) kill -SEGV $$ ;;
  *HANG*) sleep 60 ;;
  *WRITE*) sleep 0.2; echo "$PWD" >produced.txt; cat produced.txt ;;
esac
FAKE
chmod +x "$t/fake/bin/castem99"
mkdir "$t/fake/lib"
echo "fake solver" >"$t/fake/lib/solver.so"
for k in BUSINESS ABNORMAL MENTION CRASH HANG WRITE; do echo "* $k" >"$t/$k.dgibi"; done

# no oracle: blocked, never faked
expect 77 "$run" "$t/WRITE.dgibi" "$t/o-blocked"
[[ "$(field "$t/o-blocked" .status)" == blocked ]] || fail "blocked status"
expect 0 "$install" --dry-run
[[ ! -e $GIBIANE_BENCH_ROOT/oracle-manifest.json ]] || fail "dry-run wrote a manifest"
if ! grep -qE "^castem[0-9]+$" <(compgen -c castem) && [[ -z "$(find /opt /usr/local -maxdepth 4 -name 'castem[0-9]*' 2>/dev/null)" ]]; then
  expect 77 "$install"
  [[ "$(jq -r .status "$GIBIANE_BENCH_ROOT/oracle-manifest.json")" == BLOCKED ]] || fail "BLOCKED manifest"
  expect 77 "$run" "$t/WRITE.dgibi" "$t/o-blocked2"
fi

# archive install, idempotent re-run, verification
tar -C "$t/fake" -czf "$t/fake.tar.gz" bin lib
expect 1 "$install" --tarball "$t/fake.tar.gz" --sha256 "$(printf '0%.0s' {1..64})"
expect 0 "$install" --tarball "$t/fake.tar.gz"
m="$GIBIANE_BENCH_ROOT/oracle-manifest.json"
first="$(jq 'del(.recorded_at, .smoke_test)' "$m")"
expect 0 "$install" --tarball "$t/fake.tar.gz"
[[ "$(jq 'del(.recorded_at, .smoke_test)' "$m")" == "$first" ]] || fail "install not idempotent"
expect 0 "$install" --verify
expect 0 "$install"
[[ "$(find "$GIBIANE_BENCH_ROOT/oracle" -mindepth 1 -maxdepth 1 | wc -l)" == 1 ]] || fail "staging left behind"
echo "not a cast3m" >"$t/junk"
tar -C "$t" -czf "$t/junk.tar.gz" junk
expect 77 "$install" --tarball "$t/junk.tar.gz"
[[ "$(jq -r .status "$m")" == VERIFIED ]] || fail "a failed install discarded the verified manifest"
expect 1 "$install" --url https://example.com/castem.tar.gz

# classification, independent of exit code
expect 1 "$run" "$t/BUSINESS.dgibi" "$t/o-business"
[[ "$(field "$t/o-business" '"\(.status) \(.exit_code)"')" == "cast3m_error 0" ]] || fail business
expect 1 "$run" "$t/ABNORMAL.dgibi" "$t/o-abnormal"
expect 0 "$run" "$t/MENTION.dgibi" "$t/o-mention"
[[ "$(field "$t/o-mention" '.error_mentions|length')" == 1 ]] || fail mention
expect 3 "$run" "$t/CRASH.dgibi" "$t/o-crash"
[[ "$(field "$t/o-crash" .signal)" == 11 ]] || fail signal
expect 4 "$run" --timeout 1 "$t/HANG.dgibi" "$t/o-hang"
[[ "$(field "$t/o-hang" '.wall_time_s < 10')" == true ]] || fail "timeout not enforced"
expect 2 "$run" "$t/WRITE.dgibi" "$t/o-hang"

# concurrent runs are isolated and cleaned up
pids=()
for i in 1 2 3 4; do
  "$run" "$t/WRITE.dgibi" "$t/o-par$i" >/dev/null &
  pids+=($!)
done
for p in "${pids[@]}"; do wait "$p" || fail "parallel run"; done
[[ "$(cat "$t"/o-par*/work/produced.txt | sort -u | wc -l)" == 4 ]] || fail "runs shared a directory"
[[ "$(field "$t/o-par1" '.oracle_verified and .peak_rss_kib > 0')" == true ]] || fail metadata
[[ -z "$(ls -A "$GIBIANE_BENCH_ROOT/runs-rust")" ]] || fail "run dirs left behind"

# tampering is caught, including behind an unchanged launcher
solver="$(jq -r .install_dir "$m")/lib/solver.so"
echo "patched" >>"$solver"
expect 1 "$install" --verify
expect 77 "$run" "$t/WRITE.dgibi" "$t/o-tamper-solver"
[[ "$(field "$t/o-tamper-solver" .oracle_verified)" == false ]] || fail "tampered solver verified"
echo "fake solver" >"$solver"
expect 0 "$run" "$t/WRITE.dgibi" "$t/o-restored"
rm "$solver"
expect 77 "$run" "$t/WRITE.dgibi" "$t/o-missing-solver"
echo "fake solver" >"$solver"
echo "# changed" >>"$(jq -r .launcher_path "$m")"
expect 1 "$install" --verify
expect 77 "$run" "$t/WRITE.dgibi" "$t/o-tamper"

# a binary linked from outside the install is covered too
cp -R "$t/fake" "$t/linked"
echo "external solver" >"$t/external.so"
ln -sf "$t/external.so" "$t/linked/lib/solver.so"
expect 0 "$install" --existing "$t/linked"
echo "patched" >>"$t/external.so"
expect 77 "$run" "$t/WRITE.dgibi" "$t/o-tamper-link"

echo "PASS: oracle script plumbing (fake launcher)"

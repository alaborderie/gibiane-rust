#!/usr/bin/env bash
# Register an official Cast3M install as the benchmark oracle. Idempotent.
# This script never accepts a licence and never runs a vendor installer.
set -euo pipefail

ROOT="${GIBIANE_BENCH_ROOT:-$HOME/.local/share/gibiane-benchmark}"
MANIFEST="$ROOT/oracle-manifest.json"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RUNNER="$SCRIPT_DIR/run_cast3m_oracle.sh"

usage() {
  cat >&2 <<'USAGE'
Usage: install_cast3m.sh [SOURCE] [options]

SOURCE (default: discover an existing install)
  --tarball PATH   official archive you downloaded after accepting its licence
  --existing DIR   directory of an already installed Cast3M
  --url URL        https link on cea.fr that CEA gave you
  --verify         re-check the recorded install, change nothing

Options
  --sha256 HEX     expected SHA256 of the archive (--tarball or --url)
  --launcher PATH  castemNN launcher, when detection picks none or the wrong one
  --version TEXT   version, when the launcher name does not carry it
  --dry-run        print the plan, write nothing

Exit: 0 verified, 1 failed, 2 usage, 77 blocked (nothing to install from).
USAGE
}

die() { echo "error: $*" >&2; exit 1; }
sha_of() { sha256sum -- "$1" | cut -d' ' -f1; }

mode=discover
source_arg=""
expected_sha=""
launcher=""
version=""
dry=0
set_mode() {
  [[ $mode == discover ]] || { echo "choose one SOURCE" >&2; exit 2; }
  mode="$1"
}
while (($#)); do
  case "$1" in
    --tarball | --existing | --url) set_mode "${1#--}"; source_arg="${2:?$1 needs a value}"; shift 2 ;;
    --verify) set_mode verify; shift ;;
    --sha256) expected_sha="${2:?--sha256 needs a value}"; shift 2 ;;
    --launcher) launcher="${2:?--launcher needs a value}"; shift 2 ;;
    --version) version="${2:?--version needs a value}"; shift 2 ;;
    --dry-run) dry=1; shift ;;
    -h | --help) usage; exit 0 ;;
    *) echo "unknown argument: $1" >&2; usage; exit 2 ;;
  esac
done

# Newest-looking castemNN launcher below a directory.
find_launcher() {
  find "$1" -maxdepth 4 \( -type f -o -type l \) -name 'castem[0-9]*' -perm -u+x 2>/dev/null |
    grep -E '/castem[0-9]+$' | awk -F/ '{print $NF "\t" $0}' | sort -V | tail -n1 | cut -f2
}

# Digest of every file of the install, path included. Symlinks are followed, so
# a binary linked from outside the tree is covered too; link texts are recorded.
# Any unreadable file or link loop is a failure.
tree_sha() {
  (cd "$1" &&
    find -L . -type f -print0 | LC_ALL=C sort -z | xargs -0r sha256sum -- &&
    find -P . -type l -printf '%p -> %l\n' | LC_ALL=C sort) |
    sha256sum | cut -d' ' -f1
}

verify_manifest() {
  [[ -f $MANIFEST && "$(jq -r .status "$MANIFEST")" == VERIFIED ]] || return 1
  local path dir tree
  path="$(jq -r .launcher_path "$MANIFEST")"
  dir="$(jq -r .install_dir "$MANIFEST")"
  [[ -x $path && -d $dir ]] || return 1
  [[ "$(sha_of "$path")" == "$(jq -r .launcher_sha256 "$MANIFEST")" ]] || return 1
  tree="$(tree_sha "$dir")" || return 1
  [[ $tree == "$(jq -r .tree_sha256 "$MANIFEST")" ]]
}

write_manifest() { # stdin: JSON object
  local tmp
  tmp="$(mktemp "$MANIFEST.XXXXXX")"
  jq --arg at "$(date -u +%Y-%m-%dT%H:%M:%SZ)" '. + {recorded_at:$at}' >"$tmp"
  chmod 644 "$tmp"
  mv -f -- "$tmp" "$MANIFEST"
}

# Record why there is no oracle, without ever discarding a verified one.
block() {
  echo "BLOCKED: $1" >&2
  if ((!dry)) && { [[ ! -f $MANIFEST ]] || [[ "$(jq -r .status "$MANIFEST")" != VERIFIED ]]; }; then
    jq -n --arg reason "$1" '{schema:1, status:"BLOCKED", reason:$reason}' | write_manifest
  fi
  exit 77
}

if [[ $mode == verify ]]; then
  verify_manifest || die "no verified install, or it changed since it was recorded ($MANIFEST)"
  jq . "$MANIFEST"
  exit 0
fi

[[ -z $source_arg || $mode == url ]] || source_arg="$(realpath -e -- "$source_arg")"
if [[ $mode == url ]]; then
  [[ $source_arg =~ ^https://([a-z0-9-]+\.)*cea\.fr/ ]] || die "--url only accepts https links on cea.fr"
fi
if ((dry)); then
  echo "dry-run: root=$ROOT mode=$mode source=${source_arg:-<discovery>}; no files written"
  exit 0
fi

mkdir -p "$ROOT"
exec 9>"$ROOT/install.lock"
flock 9

stage=""
cleanup() { if [[ -n $stage ]]; then rm -rf -- "$stage"; fi; }
trap cleanup EXIT

install_dir=""
archive_sha=""
if [[ $mode == discover ]]; then
  if verify_manifest; then
    echo "already verified: $(jq -r .launcher_path "$MANIFEST")"
    exit 0
  fi
  if [[ -z $launcher ]]; then
    launcher="$(compgen -c castem | grep -E '^castem[0-9]+$' | sort -V | tail -n1 || true)"
    [[ -z $launcher ]] || launcher="$(command -v "$launcher")"
  fi
  if [[ -z $launcher ]]; then
    for dir in "$ROOT/oracle" /opt /usr/local "$HOME/.local/opt" "$HOME"/CAST3M* "$HOME"/Cast3M*; do
      [[ -d $dir ]] || continue
      launcher="$(find_launcher "$dir" || true)"
      [[ -z $launcher ]] || break
    done
  fi
  [[ -n $launcher ]] || block "no Cast3M install found and no --tarball/--existing/--url given; see docs/oracle-status.md"
  # A launcher on PATH says nothing about where the rest lives; fingerprint its
  # own directory unless that is a shared one.
  install_dir="$(dirname "$(realpath -e -- "$launcher")")"
  case "$install_dir" in
    /usr/bin | /usr/local/bin | "$HOME/.local/bin") die "launcher is in a shared bin dir; rerun with --existing <cast3m dir> --launcher $launcher" ;;
    */bin) install_dir="${install_dir%/bin}" ;;
  esac
elif [[ $mode == existing ]]; then
  [[ -d $source_arg ]] || die "not a directory: $source_arg"
  install_dir="$source_arg"
else
  mkdir -p "$ROOT/oracle"
  stage="$(mktemp -d "$ROOT/oracle/.stage.XXXXXX")"
  archive="$source_arg"
  if [[ $mode == url ]]; then
    archive="$stage/download"
    curl --fail --location --proto '=https' --proto-redir '=https' --retry 2 -o "$archive" "$source_arg" ||
      block "download refused or failed for $source_arg"
  fi
  archive_sha="$(sha_of "$archive")"
  [[ -z $expected_sha || ${expected_sha,,} == "$archive_sha" ]] ||
    die "SHA256 mismatch: expected $expected_sha, got $archive_sha"
  install_dir="$ROOT/oracle/${archive_sha:0:16}"
  if [[ ! -d $install_dir ]]; then
    need=$(($(stat -c %s "$archive") * 4 / 1024))
    free=$(df --output=avail -k "$ROOT" | tail -n1)
    ((free > need)) || die "not enough disk space: need about ${need} KiB, have ${free} KiB"
    mkdir "$stage/tree"
    tar -xf "$archive" -C "$stage/tree" --no-same-owner || die "cannot extract archive (tar formats only)"
    mv -- "$stage/tree" "$install_dir"
  fi
fi

[[ -n $launcher ]] || launcher="$(find_launcher "$install_dir" || true)"
[[ -n $launcher ]] || block "no castemNN launcher under $install_dir. If it holds a vendor installer, read its licence, run it yourself, then rerun with --existing <installed dir>"
[[ -x $launcher ]] || die "launcher is not executable: $launcher"
launcher="$(cd "$(dirname "$launcher")" && pwd)/$(basename "$launcher")"

version_source=user
if [[ -z $version ]]; then
  [[ $(basename "$launcher") =~ ^castem([0-9]{2})$ ]] || die "cannot tell the version from $launcher; pass --version"
  version="20${BASH_REMATCH[1]}"
  version_source="launcher-name"
fi

[[ -n $stage ]] || { mkdir -p "$ROOT/oracle"; stage="$(mktemp -d "$ROOT/oracle/.stage.XXXXXX")"; }
printf "OPTI ECHO 0;\nMESS 'ORACLE_OK';\nFIN;\n" >"$stage/smoke.dgibi"
rc=0
GIBIANE_BENCH_ROOT="$ROOT" "$RUNNER" --timeout 120 --launcher "$launcher" \
  "$stage/smoke.dgibi" "$stage/smoke" >/dev/null || rc=$?
if ((rc != 0)) || ! grep -Eq '^[[:space:]]*ORACLE_OK[[:space:]]*$' "$stage/smoke/stdout.log"; then
  tail -n 20 "$stage/smoke/stdout.log" "$stage/smoke/stderr.log" >&2 || true
  die "smoke test failed (runner exit $rc); manifest not updated"
fi

tree="$(tree_sha "$install_dir")" || die "cannot fingerprint every file under $install_dir"
jq -n \
  --arg version "$version" --arg version_source "$version_source" \
  --arg dir "$install_dir" --arg launcher "$launcher" \
  --arg launcher_sha "$(sha_of "$launcher")" --arg tree_sha "$tree" \
  --arg mode "$mode" --arg source "$source_arg" --arg archive_sha "$archive_sha" \
  --slurpfile smoke "$stage/smoke/result.json" \
  '{schema:1, status:"VERIFIED", version:$version, version_source:$version_source,
    install_dir:$dir, launcher_path:$launcher, launcher_sha256:$launcher_sha, tree_sha256:$tree_sha,
    source:{mode:$mode, path:$source, archive_sha256:(if $archive_sha == "" then null else $archive_sha end)},
    smoke_test:($smoke[0] | {status, exit_code, wall_time_s, peak_rss_kib})}' | write_manifest
jq . "$MANIFEST"

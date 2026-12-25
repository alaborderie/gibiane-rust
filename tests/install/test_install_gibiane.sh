#!/usr/bin/env bash
# Tests of scripts/install_gibiane.sh. Everything is written under
# target/install-test.*, in prefixes whose path contains spaces.
# Part 1 builds the real engine. Part 2 uses the real Cargo on two tiny witness
# programs to check which binary gets installed. Part 3 replaces rustup with a
# shell FAKE to reach the failure and upgrade paths; it says nothing about a real
# build.
set -euo pipefail

repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
install="$repo/scripts/install_gibiane.sh"
mkdir -p "$repo/target"
t="$(mktemp -d "$repo/target/install-test.XXXXXX")"
trap 'chmod -R u+w -- "$t"; rm -rf -- "$t"' EXIT

fail() { echo "FAIL: $*" >&2; exit 1; }
expect() { # expect CODE cmd...
  local want="$1" rc=0
  shift
  "$@" >"$t/last.log" 2>&1 || rc=$?
  [[ $rc == "$want" ]] || { cat "$t/last.log" >&2; fail "exit $rc, wanted $want: $*"; }
}
said() { grep -qF -- "$1" "$t/last.log" || { cat "$t/last.log" >&2; fail "message absent: $1"; }; }
# Content, inode, mode and mtime of every file and link below a directory.
snapshot() {
  find "$1" ! -type d ! -name install.lock -printf '%P %i %m %T@ %l ' \( -type f -exec sha256sum {} \; -o -printf '\n' \) | sort
}

# --- part 1: real build ------------------------------------------------------
p="$t/préfixe avec espaces"
expect 2 "$install"
expect 0 "$install" --prefix "$p" --check
[[ ! -e $p ]] || fail "--check wrote into the prefix"
expect 0 "$install" --prefix "$p"
said "installé :"
[[ -x $p/bin/gibiane ]] || fail "no installed binary"
first="$(snapshot "$p")"
expect 0 "$install" --prefix "$p"
said "déjà à jour"
[[ $(snapshot "$p") == "$first" ]] || fail "re-run changed the install"

# Original bar case: official oracle first on the same input, then the binary.
case_file="$repo/corpus/v1/bar_axial.dgibi"
rc=0
"$repo/scripts/run_cast3m_oracle.sh" "$case_file" "$t/oracle" >"$t/oracle.log" 2>&1 || rc=$?
case $rc in
  0) echo "oracle Cast3M : exécuté (ses valeurs ne sont pas comparées ici)" ;;
  77) echo "oracle Cast3M : BLOQUÉ ($(jq -r .reason "$t/oracle/result.json"))" ;;
  *) cat "$t/oracle.log" >&2; fail "oracle run failed with exit $rc" ;;
esac
(cd "$t" && "$p/bin/gibiane" "$case_file") >"$t/bar.log" || { cat "$t/bar.log"; fail "bar case failed"; }
grep -q 'GBM_END' "$t/bar.log" || fail "bar case did not finish"
while read -r name value rtol atol; do
  got="$(awk -v k="$name" '$1 == "GBM" && $2 == k {print $4}' "$t/bar.log")"
  [[ -n $got ]] || fail "bar: $name not printed"
  awk -v a="$got" -v b="$value" -v r="$rtol" -v t="$atol" 'function abs(x) {return x < 0 ? -x : x}
    BEGIN {exit !(abs(a - b) <= t + r * (abs(a) > abs(b) ? abs(a) : abs(b)))}' ||
    fail "bar: $name = $got, analytical reference $value"
  echo "barre : $name = $got (référence analytique $value)"
done < <(jq -r '.cases[] | select(.id == "bar_axial") | .references | to_entries[]
  | "\(.key) \(.value.value) \(.value.rtol) \(.value.atol)"' "$repo/corpus/v1/manifest.json")

# --- part 2: real Cargo, two witness worktrees, one CARGO_TARGET_DIR ---------
for v in alpha beta; do
  d="$t/témoin $v"
  mkdir -p "$d/scripts" "$d/src"
  cp "$install" "$d/scripts/"
  cp "$repo/rust-toolchain.toml" "$d/"
  printf '[package]\nname = "gibiane-cli"\nversion = "0.1.0"\nedition = "2021"\n[[bin]]\nname = "gibiane"\npath = "src/main.rs"\n[workspace]\n' >"$d/Cargo.toml"
  echo "fn main() { println!(\"$v\"); }" >"$d/src/main.rs"
  (cd "$d" && cargo generate-lockfile --offline -q)
done
# flock, observed: says when a run reaches the prefix lock (descriptor 9)
mkdir "$t/watch"
cat >"$t/watch/flock" <<WATCH
#!/usr/bin/env bash
[[ \$1 != 9 || -z \${WAITING:-} ]] || : >"\$WAITING"
exec "$(command -v flock)" "\$@"
WATCH
chmod +x "$t/watch/flock"
witness() { # witness NAME PREFIX
  env PATH="$t/watch:$PATH" CARGO_TARGET_DIR="$t/cible partagée" \
    "$t/témoin $1/scripts/install_gibiane.sh" --prefix "$2"
}
coherent() { # the installed binary runs as $2 and the receipt names it
  [[ $("$1/bin/gibiane") == "$2" ]] || fail "binary is $("$1/bin/gibiane"), not $2"
  [[ $(cat "$1/share/gibiane/install.sha256") == "$(sha256sum <"$1/bin/gibiane" | cut -d' ' -f1)" ]] ||
    fail "receipt does not match the binary"
}

# A builds and waits for its prefix. Meanwhile another worktree and then its own
# checkout, edited, compile under the same root. A must still install its build.
a="$t/témoin A"
mkdir -p "$a/share/gibiane"
exec 8>>"$a/share/gibiane/install.lock"
flock 8
WAITING="$t/waiting" witness alpha "$a" >"$t/a.log" 2>&1 8>&- &
pid=$!
for _ in {1..1200}; do
  [[ -e $t/waiting ]] && break
  kill -0 "$pid" 2>/dev/null || break
  sleep 0.1
done
[[ -e $t/waiting ]] || { cat "$t/a.log" >&2; fail "first witness never reached the lock"; }
expect 0 witness beta "$t/témoin B"
coherent "$t/témoin B" beta
echo 'fn main() { println!("alpha modifié"); }' >"$t/témoin alpha/src/main.rs"
expect 0 witness alpha "$t/témoin C"
coherent "$t/témoin C" "alpha modifié"
exec 8>&-
wait "$pid" || { cat "$t/a.log" >&2; fail "first witness failed"; }
coherent "$a" alpha
expect 0 witness alpha "$a" # A is still ours: the next run upgrades it
coherent "$a" "alpha modifié"

# A target chosen after a first build moves Cargo's executable. The older one
# stays at the former path: only the one Cargo reports may be installed.
host="$(cd "$repo" && rustc -vV | sed -n 's/^host: //p')"
d="$t/témoin alpha"
g="$t/préfixe cible"
says() { echo "fn main() { println!(\"$1\"); }" >"$d/src/main.rs"; }
says avant
expect 0 witness alpha "$g"
mkdir "$d/.cargo"
printf '[build]\ntarget = "%s"\n' "$host" >"$d/.cargo/config.toml"
says config
expect 0 witness alpha "$g"
coherent "$g" config
says "config neuve"
expect 0 witness alpha "$g"
coherent "$g" "config neuve"
before="$(snapshot "$g")"
expect 0 witness alpha "$g" # Cargo reports a fresh artifact too
said "déjà à jour"
[[ $(snapshot "$g") == "$before" ]] || fail "fresh build changed the install"
rm -r "$d/.cargo"
says "sans config" # back to the first path
expect 0 witness alpha "$g"
coherent "$g" "sans config"
says variable
CARGO_BUILD_TARGET="$host" expect 0 witness alpha "$g"
coherent "$g" variable
# a real Cargo failure, with the former executables still on disk
echo 'fn main() { erreur }' >"$d/src/main.rs"
before="$(snapshot "$g")"
expect 1 witness alpha "$g"
said "n'a pas été touchée"
[[ $(snapshot "$g") == "$before" ]] || fail "failed real build changed the install"

# a missing tool is named, not reported by the shell as status 127
mkdir "$t/nopath"
for tool in rustup cc sha256sum flock; do ln -s "$(command -v "$tool")" "$t/nopath/$tool"; done
ln -s "$(command -v dirname)" "$t/nopath/dirname"
expect 1 env PATH="$t/nopath" "$BASH" "$install" --prefix "$t/sans outil"
said "prérequis absent : realpath"
[[ ! -e "$t/sans outil" ]] || fail "missing tool still wrote"
ln -s "$(command -v realpath)" "$t/nopath/realpath"
expect 1 env PATH="$t/nopath" "$BASH" "$install" --prefix "$t/sans outil"
said "prérequis absent : jq"
[[ ! -e "$t/sans outil" ]] || fail "missing jq still wrote"

# --- part 3: FAKE rustup -----------------------------------------------------
mkdir "$t/fake"
cat >"$t/fake/rustup" <<'FAKE'
#!/usr/bin/env bash
if [[ $1 == toolchain ]]; then echo "${FAKE_TOOLCHAIN:-1.99.1}-x86_64-fake"; exit; fi
[[ $RUSTUP_AUTO_INSTALL == 0 && $CARGO_INCREMENTAL == 0 ]] || exit 9
echo "$*" >>"$FAKE_CALLS"
[[ -z ${FAKE_FAIL:-} ]] || exit 101
while [[ $1 != --target-dir ]]; do shift; done
mkdir -p "$2/release"
printf '#!/bin/sh\necho %s\n' "$FAKE_BUILD" >"$2/release/gibiane"
chmod +x "$2/release/gibiane"
for ((n = 0; n < ${FAKE_ARTIFACTS:-1}; n++)); do
  printf '{"reason":"compiler-artifact","target":{"kind":["bin"],"name":"gibiane"},"executable":"%s","fresh":true}\n' \
    "$2/release/gibiane"
done
FAKE
chmod +x "$t/fake/rustup"
export FAKE_CALLS="$t/calls" FAKE_BUILD=v1
fake() { env PATH="$t/fake:$PATH" CARGO_TARGET_DIR="$t/fake target" "$install" "$@"; }

q="$t/autre préfixe"
FAKE_TOOLCHAIN=1.98.0 expect 1 fake --prefix "$q"
said "toolchain Rust 1.99.1 absente"
[[ ! -e $FAKE_CALLS && ! -e $q ]] || fail "missing toolchain still built or wrote"

expect 0 fake --prefix "$q"
grep -qF -- '--release --locked --offline --jobs 2' "$FAKE_CALLS" || fail "build flags: $(cat "$FAKE_CALLS")"

# failed build keeps the existing install
before="$(snapshot "$q")"
FAKE_FAIL=1 FAKE_BUILD=v2 expect 1 fake --prefix "$q"
said "n'a pas été touchée"
[[ $(snapshot "$q") == "$before" ]] || fail "failed build changed the install"

# no executable named, or two: nothing is taken from the former path
for count in 0 2; do
  FAKE_ARTIFACTS=$count FAKE_BUILD=v2 expect 1 fake --prefix "$q"
  said "exécutable gibiane unique"
  [[ $(snapshot "$q") == "$before" ]] || fail "$count artifacts changed the install"
done

# upgrade of our own binary
FAKE_BUILD=v2 expect 0 fake --prefix "$q"
[[ $("$q/bin/gibiane") == v2 ]] || fail "upgrade did not replace the binary"

# a modified binary and a foreign file are both left alone
echo "# modifié" >>"$q/bin/gibiane"
before="$(snapshot "$q")"
FAKE_BUILD=v3 expect 1 fake --prefix "$q"
[[ $(snapshot "$q") == "$before" ]] || fail "modified binary was overwritten"
r="$t/préfixe tiers"
mkdir -p "$r/bin"
echo "fichier tiers" >"$r/bin/gibiane"
expect 1 fake --prefix "$r"
[[ $(cat "$r/bin/gibiane") == "fichier tiers" ]] || fail "foreign file was overwritten"

# a symlink is refused and its target kept
s="$t/préfixe lien"
mkdir -p "$s/bin"
echo "cible" >"$t/cible"
ln -s "$t/cible" "$s/bin/gibiane"
expect 1 fake --prefix "$s"
[[ -L $s/bin/gibiane && $(cat "$t/cible") == cible ]] || fail "symlink or its target changed"

# the run fails with that message and leaves the prefix as it was
refused() { # refused PREFIX MESSAGE
  local was
  was="$(snapshot "$1")"
  expect 1 fake --prefix "$1"
  said "$2"
  [[ $(snapshot "$1") == "$was" ]] || fail "refused run changed $1"
}

# a copy identical to this build, without a receipt, is not ours
export FAKE_BUILD=v1
i="$t/préfixe copie"
mkdir -p "$i/bin"
expect 0 fake --prefix "$t/préfixe témoin" # rebuilds v1 in the fake target
cp "$t/préfixe témoin/bin/gibiane" "$i/bin/gibiane"
chmod 600 "$i/bin/gibiane"
refused "$i" "reçu valide"
# nor is it with a receipt that is not exactly ours
mkdir -p "$i/share/gibiane"
{ cat "$t/préfixe témoin/share/gibiane/install.sha256"; echo "ligne tierce"; } >"$i/share/gibiane/install.sha256"
refused "$i" "reçu valide"

# a receipt without a binary is kept
o="$t/préfixe orphelin"
mkdir -p "$o/share/gibiane"
echo "empreinte tierce" >"$o/share/gibiane/install.sha256"
refused "$o" "existe sans"
[[ ! -e $o/bin/gibiane ]] || fail "orphan receipt: binary installed"

# a symlinked directory, receipt or lock never leads a write outside the prefix
out="$t/dehors"
mkdir "$out"
echo "tiers" >"$out/fichier"
outside="$(snapshot "$out")"
for link in bin share share/gibiane share/gibiane/install.sha256 share/gibiane/install.lock; do
  l="$t/préfixe lien ${link//\//-}"
  mkdir -p "$(dirname "$l/$link")"
  case $link in
    *install.*) ln -s "$out/$(basename "$link")" "$l/$link" ;;
    *) ln -s "$out" "$l/$link" ;;
  esac
  refused "$l" "n'est pas un"
  [[ $(snapshot "$out") == "$outside" ]] || fail "$link: wrote outside the prefix"
done

# a read-only receipt directory fails before the binary is touched
u="$t/préfixe lecture seule"
FAKE_BUILD=v1 expect 0 fake --prefix "$u"
chmod 500 "$u/share/gibiane"
before="$(snapshot "$u")"
FAKE_BUILD=v2 expect 1 fake --prefix "$u"
[[ $(snapshot "$u") == "$before" ]] || fail "read-only state: install changed"
chmod 700 "$u/share/gibiane"
FAKE_BUILD=v3 expect 0 fake --prefix "$u"
coherent "$u" v3

# FAKE mv and ln: fail, or send TERM, while the receipt is being committed
# shellcheck disable=SC2034 # both are read through ${!real}
real_mv="$(command -v mv)" real_ln="$(command -v ln)"
mkdir "$t/broken"
for tool in mv ln; do
  real="real_$tool"
  cat >"$t/broken/$tool" <<BROKEN
#!/usr/bin/env bash
if [[ \${!#} == */install.sha256 ]]; then
  [[ \${BREAK:-} != fail ]] || exit 1
  [[ \${BREAK:-} != term ]] || kill -TERM \$PPID
fi
exec "${!real}" "\$@"
BROKEN
  chmod +x "$t/broken/$tool"
done
broken() { env PATH="$t/broken:$t/fake:$PATH" CARGO_TARGET_DIR="$t/fake target" "$install" "$@"; }

# upgrade: the old binary comes back, same inode, and the next upgrade works
before="$(snapshot "$u")"
BREAK=fail FAKE_BUILD=v4 expect 1 broken --prefix "$u"
said "restauré"
[[ $(snapshot "$u") == "$before" ]] || fail "failed receipt write: old install not restored"
FAKE_BUILD=v4 expect 0 fake --prefix "$u"
coherent "$u" v4
# TERM during the commit does not split binary and receipt
BREAK=term FAKE_BUILD=v5 expect 0 broken --prefix "$u"
coherent "$u" v5

# first install: nothing is left, and the retry succeeds
n="$t/préfixe neuf"
BREAK=fail FAKE_BUILD=v1 expect 1 broken --prefix "$n"
said "a été retiré"
[[ -z $(find "$n" -type f ! -name install.lock) ]] || fail "failed first install left files"
FAKE_BUILD=v1 expect 0 fake --prefix "$n"
coherent "$n" v1

# two installs wait for the lock, then both finish with a matching receipt
c="$t/préfixe concurrent"
mkdir -p "$c/share/gibiane"
exec 8>>"$c/share/gibiane/install.lock"
flock 8
: >"$FAKE_CALLS"
pids=()
for v in v1 v2; do
  env PATH="$t/fake:$PATH" CARGO_TARGET_DIR="$t/fake $v" FAKE_BUILD=$v \
    "$install" --prefix "$c" >"$t/$v.log" 2>&1 8>&- &
  pids+=($!)
done
for _ in {1..100}; do
  (($(wc -l <"$FAKE_CALLS") == 2)) && break
  sleep 0.1
done
sleep 0.5
[[ ! -e $c/bin/gibiane ]] || fail "installed while the lock was held"
exec 8>&-
for pid in "${pids[@]}"; do wait "$pid" || { cat "$t"/v?.log >&2; fail "concurrent install failed"; }; done
coherent "$c" "$("$c/bin/gibiane")"

expect 1 fake --prefix /usr/local
said "préfixe refusé"
[[ -z $(find "$t" -name '.gibiane.*' -o -name '.install.*' -o -name '.prepared.*') ]] || fail "temporary file left behind"

echo "OK : tests d'installation"

#!/usr/bin/env bash
# Build the Rust engine from this checkout and install it as PREFIX/bin/gibiane.
# No sudo, no download, no global setting. It replaces only a binary that it
# installed itself. See docs/install-gibiane.md.
set -euo pipefail

usage() {
  cat >&2 <<'USAGE'
Usage : install_gibiane.sh --prefix DIR [--jobs N] [--check]

  --prefix DIR  préfixe utilisateur ; le binaire va dans DIR/bin/gibiane
  --jobs N      jobs de compilation (défaut : 2)
  --check       diagnostique les prérequis, n'écrit rien

CARGO_TARGET_DIR choisit la racine de compilation (défaut : target/ du dépôt) ;
chaque worktree y compile dans son propre sous-dossier.

Code de sortie : 0 succès, 1 échec, 2 usage.
USAGE
}

die() { echo "erreur : $*" >&2; exit 1; }
bad_usage() { echo "erreur : $*" >&2; usage; exit 2; }

prefix=""
jobs=2
check=0
while (($#)); do
  case "$1" in
    --prefix) prefix="${2:-}"; [[ -n $prefix ]] || bad_usage "--prefix attend un dossier"; shift 2 ;;
    --jobs) jobs="${2:-}"; [[ $jobs =~ ^[1-9][0-9]*$ ]] || bad_usage "--jobs attend un entier positif"; shift 2 ;;
    --check) check=1; shift ;;
    -h | --help) usage; exit 0 ;;
    *) bad_usage "argument inconnu : $1" ;;
  esac
done
[[ -n $prefix ]] || bad_usage "--prefix est obligatoire"

# Before the first use of any of them, so a missing one is reported as such.
for tool in rustup cc sha256sum flock realpath jq; do
  command -v "$tool" >/dev/null || die "prérequis absent : $tool"
done

repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
prefix="$(realpath -m -- "$prefix")"
target="$(realpath -m -- "${CARGO_TARGET_DIR:-$repo/target}")"
dest="$prefix/bin/gibiane"
state="$prefix/share/gibiane"
record="$state/install.sha256"
sha_of() { sha256sum <"$1" | cut -d' ' -f1; }
# Cargo gives two worktrees the same artifact path, and can take one's build for
# the other's: each checkout builds in a directory named after its own path.
key="$(printf '%s' "$repo" | sha256sum | cut -c1-16)"
build="$target/gibiane-install/$key"

# rustup must never fetch a toolchain or a component behind the user's back.
export RUSTUP_AUTO_INSTALL=0 CARGO_INCREMENTAL=0
unset CARGO_BUILD_TARGET

[[ $EUID != 0 ]] || die "ne pas lancer avec sudo ou en root : l'installation est par utilisateur"
[[ -f $repo/Cargo.lock ]] || die "Cargo.lock absent de $repo"
channel="$(sed -n 's/^channel *= *"\([^"]*\)".*/\1/p' "$repo/rust-toolchain.toml")"
[[ -n $channel ]] || die "canal illisible dans $repo/rust-toolchain.toml"
toolchains="$(rustup toolchain list)" || die "rustup toolchain list a échoué"
grep -qE "^$channel(-| |\$)" <<<"$toolchains" ||
  die "toolchain Rust $channel absente. Installez-la vous-même : rustup toolchain install $channel --profile minimal"

# The nearest existing directory decides whether the prefix is the user's.
parent="$prefix"
while [[ ! -e $parent ]]; do parent="$(dirname "$parent")"; done
[[ -d $parent && -O $parent && -w $parent ]] ||
  die "préfixe refusé : $parent n'est pas un dossier inscriptible à vous"

# Nothing is written through a symlink below the prefix, and only an ordinary
# file is ever read or replaced.
check_paths() {
  local path
  for path in "$prefix/bin" "$prefix/share" "$state"; do
    if [[ -L $path ]] || { [[ -e $path ]] && [[ ! -d $path ]]; }; then
      die "$path existe et n'est pas un dossier ordinaire ; rien n'a été remplacé"
    fi
  done
  for path in "$dest" "$record" "$state/install.lock"; do
    if [[ -L $path ]] || { [[ -e $path ]] && [[ ! -f $path ]]; }; then
      die "$path existe et n'est pas un fichier ordinaire ; rien n'a été remplacé"
    fi
  done
}
# Refuse what we could never replace, before spending a build on it.
check_paths

if ((check)); then
  echo "prérequis présents : toolchain $channel, cc ; préfixe $prefix ; compilation dans $build"
  df -Ph -- "$parent" | awk 'NR == 2 {print "espace libre près du préfixe : " $4}'
  exit 0
fi

staged=""
tmp_bin=""
tmp_record=""
backup=""
trap 'rm -f -- ${staged:+"$staged"} ${tmp_bin:+"$tmp_bin"} ${tmp_record:+"$tmp_record"} ${backup:+"$backup"}' EXIT

# Another run from this checkout must not rebuild between our build and our copy.
mkdir -p -- "$build"
exec 7>>"$build/build.lock"
flock 7
echo "compilation release (toolchain $channel, $jobs jobs, hors ligne) dans $build"
# A shared build.build-dir setting would mix worktrees again: override it too.
messages="$(cd "$repo" && CARGO_BUILD_BUILD_DIR="$build" rustup run "$channel" cargo build --release \
  --locked --offline --jobs "$jobs" --target-dir "$build" -p gibiane-cli --bin gibiane \
  --message-format=json-render-diagnostics)" ||
  die "compilation échouée ; l'installation existante n'a pas été touchée"
# Only Cargo knows where this build put the binary: a configured build.target
# moves it and leaves an older one at the former path. A fresh one is listed too.
built="$(jq -ers '[.[] | select(.reason == "compiler-artifact" and .target.name == "gibiane"
  and .target.kind == ["bin"] and .executable != null) | .executable]
  | if length == 1 then .[0] else empty end' <<<"$messages")" ||
  die "Cargo n'a pas désigné un exécutable gibiane unique ; l'installation existante n'a pas été touchée"
# From here on only this private copy is run, hashed and installed.
staged="$(mktemp "$build/.prepared.XXXXXX")"
cp -- "$built" "$staged"
chmod 755 "$staged"
exec 7>&-
"$staged" --version >/dev/null || die "le binaire compilé ne s'exécute pas : $built"
new_sha="$(sha_of "$staged")"

check_paths # again: the build leaves time for the prefix to change
mkdir -p -- "$prefix/bin" "$state"
exec 9>>"$state/install.lock"
flock 9
check_paths

# A binary is ours only if our receipt names it, even when it equals this build.
# A receipt without a binary may belong to someone else: keep it too.
old_sha=""
if [[ -e $dest ]]; then
  old_sha="$(sha_of "$dest")"
  cmp -s -- "$record" <(printf '%s\n' "$old_sha") ||
    die "$dest n'a pas de reçu valide dans $record (fichier tiers ou modifié) ; rien n'a été remplacé"
elif [[ -e $record ]]; then
  die "$record existe sans $dest ; déplacez ce reçu ; rien n'a été remplacé"
fi

if [[ $old_sha == "$new_sha" && -x $dest ]]; then
  echo "déjà à jour : $dest"
  exit 0
fi

# Prepare both files before touching either destination.
tmp_bin="$(mktemp "$prefix/bin/.gibiane.XXXXXX")"
cp -- "$staged" "$tmp_bin"
chmod 755 "$tmp_bin"
tmp_record="$(mktemp "$state/.install.XXXXXX")"
echo "$new_sha" >"$tmp_record"

# The two destinations change together: no interruption from here on.
trap '' HUP INT TERM
if [[ -z $old_sha ]]; then
  # ln refuses an existing destination, even one created since the check above.
  ln -T -- "$tmp_bin" "$dest" || die "$dest est apparu pendant l'installation ; rien n'a été remplacé"
  if ! ln -T -- "$tmp_record" "$record"; then
    rm -f -- "$dest"
    die "reçu non écrit ; le binaire ajouté a été retiré"
  fi
else
  ln -T -- "$dest" "$tmp_bin.old" || die "sauvegarde impossible ; rien n'a été remplacé"
  backup="$tmp_bin.old"
  mv -T -f -- "$tmp_bin" "$dest" || die "remplacement impossible ; rien n'a été remplacé"
  if ! mv -T -f -- "$tmp_record" "$record"; then
    if ! mv -T -f -- "$backup" "$dest"; then
      kept="$backup"
      backup=""
      die "reçu non écrit et restauration impossible ; ancien binaire conservé dans $kept"
    fi
    die "reçu non écrit ; l'ancien binaire a été restauré"
  fi
fi
echo "installé : $dest"

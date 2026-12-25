# Installer le moteur Rust

`scripts/install_gibiane.sh` compile ce dépôt et installe le binaire `gibiane`
dans un préfixe que vous choisissez, sans `sudo` ni réglage global.

Il n'installe pas Cast3M. Cast3M est le logiciel du CEA, sous sa propre
licence, et sert ici d'oracle de comparaison : voir
[oracle-status.md](oracle-status.md). Le moteur Rust s'installe et s'exécute
sans lui.

## Prérequis

- Linux, avec `rustup`, `cc` (éditeur de liens), `flock`, `sha256sum`, `realpath` et `jq`.
- La toolchain de `rust-toolchain.toml` (1.99.1), déjà installée. Le script ne
  la télécharge pas. Si elle manque, il affiche la commande à lancer vous-même :
  `rustup toolchain install 1.99.1 --profile minimal`.

## Utilisation

```bash
scripts/install_gibiane.sh --prefix "$HOME/.local" --check   # diagnostic, n'écrit rien
scripts/install_gibiane.sh --prefix "$HOME/.local"
"$HOME/.local/bin/gibiane" --version
```

`--prefix` est obligatoire. Le script ne modifie pas votre `PATH`. Ajoutez-y
`PREFIX/bin` vous-même si vous le souhaitez.

La compilation est faite par `cargo build --release --locked --offline`, avec
`CARGO_INCREMENTAL=0` et 2 jobs (`--jobs N` pour en changer). Elle se fait dans
`gibiane-install/<clé>/`, sous `target/` du dépôt ou sous `CARGO_TARGET_DIR`. La
clé vient du chemin du worktree : deux worktrees ne partagent jamais leurs
artefacts, même avec le même `CARGO_TARGET_DIR`. La première installation d'un
worktree compile donc tout, et ce cache reste sur le disque.

Le script installe l'exécutable que Cargo désigne dans ses messages JSON
(`compiler-artifact` du binaire `gibiane`), recompilé ou déjà à jour. Un
`build.target` de votre configuration Cargo déplace ce fichier sans tromper
l'installateur. La variable `CARGO_BUILD_TARGET` est ignorée. Si Cargo désigne
zéro ou plusieurs exécutables, par exemple avec deux cibles, rien n'est
installé.

Le script copie ce binaire avant de libérer son verrou de compilation.
C'est cette copie qui est exécutée, empreinte puis installée : une compilation
lancée ensuite ne change pas ce qui est installé.

## Ce qui est écrit dans le préfixe

| Fichier | Rôle |
| --- | --- |
| `bin/gibiane` | le moteur |
| `share/gibiane/install.sha256` | empreinte du binaire installé par le script |
| `share/gibiane/install.lock` | verrou contre deux installations simultanées ; il reste en place, sans effet |

- Relancer le script sans changement affiche `déjà à jour` et ne remplace rien.
- Un binaire n'est mis à jour que si le reçu `install.sha256` porte exactement
  son empreinte. Sans ce reçu, `bin/gibiane` est laissé tel quel, même s'il est
  identique à la compilation.
- Un reçu présent sans binaire est aussi laissé tel quel. Pour réinstaller après
  avoir supprimé le binaire, retirez aussi le reçu.
- `bin`, `share` et `share/gibiane` doivent être de vrais dossiers, et les trois
  fichiers de vrais fichiers. Un lien symbolique est refusé. `PREFIX` lui-même
  peut être un lien.
- Le nouveau binaire et le nouveau reçu sont préparés avant tout remplacement.
  Si le reçu ne peut pas être écrit, l'ancien binaire est restauré.
- Si la compilation échoue, l'installation existante reste en place.

Un arrêt brutal (`kill -9`, coupure de courant) entre les deux remplacements peut
laisser un binaire sans reçu valide. Le script le refuse alors : déplacez
`bin/gibiane` et `install.sha256`, puis relancez. L'ancien binaire et les fichiers
préparés peuvent rester sous les noms cachés `bin/.gibiane.*` et
`share/gibiane/.install.*`.

Pour désinstaller, retirez ces trois fichiers.

## Compiler et tester dans un worktree

Une seule commande, sans réseau et sans installation de toolchain, depuis la
racine du worktree :

```bash
RUSTUP_AUTO_INSTALL=0 CARGO_INCREMENTAL=0 cargo test --workspace --locked --offline --jobs 2
```

Chaque worktree a son propre `target/`. Ne donnez pas le même
`CARGO_TARGET_DIR` à plusieurs worktrees pour `cargo build` ou `cargo test` :
ils écrivent alors les mêmes fichiers, et Cargo peut exécuter le binaire d'un
autre worktree. Seul l'installateur isole ses artefacts.

Les tests de l'installateur écrivent sous `target/` :

```bash
tests/install/test_install_gibiane.sh
```

Ils compilent le moteur réel, l'installent dans un préfixe dont le chemin
contient des espaces, puis exécutent le cas original
`corpus/v1/bar_axial.dgibi`. L'oracle officiel est tenté d'abord sur la même
entrée. Sans installation Cast3M vérifiée, le test affiche `BLOQUÉ` : les valeurs
ne sont alors comparées qu'à la solution analytique, ce qui ne prouve pas la
compatibilité avec Cast3M. Les chemins d'échec et de mise à jour sont testés avec
un faux `rustup`. L'identité du binaire installé est testée avec le vrai Cargo sur
deux petits programmes témoins, qui ne sont pas le moteur.

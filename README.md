# Gibiane Rust · essai sur Mac et Linux

Interpréteur expérimental de Gibiane et moteur de calcul par éléments finis. La compatibilité avec Cast3M reste partielle. **[Protocole Mac Studio et prompt Claude](TEST-MAC-STUDIO.md)** · [Instructions agents](AGENTS.md) · [Vérification](.cursor/skills/verify-gibiane-rust/SKILL.md)

Prérequis de la vérification portable, Git et Python 3.9+. Rustup, Rust 1.99.1 (rust-toolchain.toml) et un éditeur de liens C. Le binaire MED avec HDF5 est séparé.

```sh
# Linux ou Mac Apple Silicon, avec rustup et un compilateur C
cargo build --release --locked -p gibiane-cli -j 2
```

```sh
target/release/gibiane --version
python3 scripts/verify.py
```

Trois calculs publics, 14 grandeurs contrôlées. Voir le chemin du rapport JSON affiché dans le terminal. `NOT_RUN` signifie que Cast3M n’a pas été exécuté. Aucun programme, exemple officiel ou fichier d’installation du CEA n’est fourni.

[Couverture de la version courante](COUVERTURE.md) · [Révision source](SOURCE_REVISION) · [Contrôles Linux et Mac](https://github.com/alaborderie/gibiane-rust/actions/workflows/mac.yml)

Après revue Codex, la version filtrée passe par une branche temporaire `verification/`. La publication sur `main` exige les deux contrôles réussis sur le même commit. Pour actualiser un clone propre, lancer `git pull --ff-only`, puis recompiler le moteur.

Les [résultats historiques](paper.html) et le [relevé du catalogue](report/evidence/cast3m-2026-blackbox/PROVENANCE.md) décrivent des versions antérieures. Les chemins locaux sont anonymisés. L’historique privé, les journaux bruts et les revues internes sont exclus. Les scripts de reconstruction du rapport historique nécessitent ces archives et les anciens commits. Les commandes de vérification ci-dessus sont autonomes. Les scripts d’installation Linux ne conviennent pas à macOS.

<!-- end public guide -->
<img src="assets/icon.svg" width="64" height="64" alt="">

## Gibiane Rust

Created in [T3 Code](https://t3.codes).

## Results and limits

[`paper.html`](paper.html) (French, offline) gives the replayed cases, the coverage of the
207-item inventory, the timings and the remaining gaps. See
[how it is built](report/README.md).

Cast3M comparison on 2026-12-26 ([current results](docs/oracle-results.md),
[emulated oracle protocol](docs/cast3m-arm64-vm-oracle.md); the
[2026-12-24 oracle sheet](docs/oracle-status.md) is historical and superseded):

- Direct measurement on an emulated Cast3M 2026.0 (macOS ARM64 under QEMU and Darling):
  the three `corpus/v1` cases and one arithmetic witness, run once each, agree with the
  Rust engine `5cc1dd0`. Cast3M raised `IEEE_INVALID_FLAG` on every run, cause unknown.
- Through the harness mode `--oracle-mode arm64-vm` (2026-12-26): the same three cases
  pass 42 of 42 checks on 14 values. The two negative cases fail, because Cast3M reports
  the error and then keeps executing, while Rust stops.
- The 15 `corpus/analytical-variants` (same three problems) pass 207 of 207 comparisons on
  69 values. Three of them are byte for byte the `corpus/v1` cases, so do not add the runs.
- The native oracle is still `BLOCKED`.
- The 1,545 external scripts are not validated: 66 reach `FIN` with exit 0 at `5cc1dd0`,
  none compared with Cast3M.

Three elementary problems do not show general compatibility. Every "not checked against
Cast3M" note below still holds. Evidence lives in `report/evidence/` of the working
repository; a published copy may be older and may not contain it.

## Installation

[Installer le moteur Rust](docs/install-gibiane.md).

## Phase change

[Changement de phase thermique](docs/phase-change.md) (`MODE ... 'THERMIQUE' 'PHASE'`), not checked against Cast3M.

## Damage and follower loads

[Endommagement scalaire et chargements suiveurs](docs/damage-follower.md) in `PASAPAS`
(`MODE ... 'ENDOMMAGEMENT' 'MAZARS'`, `CHAR 'PSUI'`, `CHAR 'FSUI'`), checked
analytically. Not checked against Cast3M: `PSUI` and `FSUI` are this engine's own names.

## Variable thermal properties

[`K` et `RHO` fonctions de la température](docs/thermal-variable.md) (`EVOLUTION` dans `MATE`), not checked against Cast3M.

## Light masses in dynamics

[Masses légères dans `DYNE` et `PASAPAS`](docs/newmark-dyne.md), not checked against Cast3M.

## HHT-α time integration

`HHT_ALPHA` in `PASAPAS`, checked analytically for linear cases with
[one unknown](docs/hht.md) and [three coupled unknowns](docs/hht-coupled.md).
Not checked against Cast3M, and the name `HHT_ALPHA` is this engine's own.

## Evaluation order

Infix operators, `**` included, run from left to right with no precedence:
`2 + 3 * 4` is 20 and `2 * 3 ** 2` is 36. Only parentheses group. A sign written
against a number belongs to it (`-3 ** 2` is 9), and `- X` alone changes the
sign of `X`.

## Exact and computed numbers

[Where a number comes from](docs/number-provenance.md): when `VIBR` gives 0 Hz, when it refuses, and what changed in the Rust API.

## Fields, geometry, files and procedures

The syntax below is this engine's own reading of Cast3M. None of it has been
checked against a Cast3M oracle.

```
L = PROG 'SINU' freq ('AMPL' a) ('PHAS' deg) times ;    PROG a 'LOGA' b 'NPAS' n ;
M = MASQ x 'SUPE'|'INFE'|'EGSU'|'EGIN'|'EGAL'|'DIFF' v ('SOMM') ;  MASQ x 'COMP' v1 v2 ;
P = BARY mesh ;            D = DIV model chpoint ;       X = COLI c1 X1 c2 X2 ... ;
G = PROJ geo (direction) 'PLAN' p1 p2 p3 | 'DROI' p1 p2 ;
G = DEDU mesh displacement (factor) ;
OPTI ACQU 'file' ; ACQU n*ENTIER x*FLOTTANT l*LISTREEL 3 ;
T = LIRE 'CSV' ('SEPA' 'PVIR') ('file') ;   T = LIRE 'MED' 'file' ;
SORT 'AVS'|'GIBI'|'MED' mesh chpoint 'name' mchaml 'name' ;
@EXCEL1 evolution 'file.csv' ;
S = EXTR_RESU table ('name' (step | time | 'component' point)) ;
C = CHARTHER chpoint (evolution | times values) ... ;
J = G_THETA model material displacement tip r_in r_out ('DIRE' vector) ('SYME') ;
I = IMPE K|M|C (omega) 'RAIDEUR'|'MASSE'|'AMORTISSEMENT' ;    # docs/harmonic-response.md
```

`SORT 'MED'` and `LIRE 'MED'` need HDF5, so they work in the separate
`gibiane-med` binary only ([docs/med.md](docs/med.md)); `gibiane` refuses them.
`SORT 'AVS'` writes quadratic elements with their corners.
`G_THETA` covers a straight traction-free crack in plane elasticity, without body
or thermal loads.

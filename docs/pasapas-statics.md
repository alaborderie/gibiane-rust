# `PASAPAS` en statique : premier état et plasticité parfaite

Corrections du 24 décembre 2026 des écarts 1 et 2 de
[thermo-mechanical-evidence.md](thermo-mechanical-evidence.md). L'écart 3 est
corrigé en dernier. Cette note historique reste telle quelle : elle décrit `db8b98d`. Aucune comparaison avec Cast3M : le lanceur officiel
a répondu `blocked` (code 77) sur chaque entrée, avant le moteur. Les références
sont des formes closes et le retour plastique à une dimension.

## Premier état (rang 0)

**Cause.** `Mechanics::start` gardait des déplacements nuls quelle que soit
l'action au premier instant, et ne calculait de multiplicateurs qu'en dynamique.
Avec `TALPHA_REFERENCE` = 50 et T = 20, la barre libre portait 720 kN et la
barre bloquée n'avait pas de réaction.

**Correction.** `Mechanics::settle` résout l'équilibre du premier instant depuis
la structure vierge, par un chargement proportionnel.

| Situation | Rang 0 |
|---|---|
| Statique, sans `DEPLACEMENTS . 0` | équilibré sous les forces, valeurs imposées et températures du premier instant |
| Statique, action nulle à cet instant | déplacements nuls, comme avant, sans résolution |
| `DEPLACEMENTS . 0` donné | celui de l'utilisateur, inchangé, même non équilibré |
| Dynamique | inchangé : l'accélération équilibre les forces |
| Pas d'équilibre possible (mécanisme, charge limite dépassée) | erreur qui nomme le « premier instant » |

**À savoir.** Une force ou un déplacement imposé non nul dès le premier instant
agit donc aussi au rang 0, qui était nul auparavant. Le choix repose sur
l'équilibre. La convention de Cast3M pour ce rang reste inconnue et devra être
comparée dès qu'un oracle sera disponible.

## Plasticité parfaite avec un nœud libre

**Cause, mesurée en traçant les itérations.** Une fois la contrainte au seuil,
le résidu de l'itération 0 vaut exactement 0, mais les deux éléments
s'écoulent : leur module tangent est nul et la matrice est singulière sur `UX`
au point (0.5, 0, 0). L'échec de factorisation était pris pour une divergence,
et couper le pas n'y change rien.

**Correction.** Elle ne vaut qu'en statique et en petits déplacements, après un
échec de factorisation dû à l'écoulement.

- La direction de recherche reçoit une part 1e-6 de la raideur élastique aux
  points qui s'écoulent. La loi, le retour radial, le résidu et les réactions
  ne changent pas.
- Chaque direction est suivie jusqu'au minimum de l'énergie, qui est convexe
  pour un matériau sans adoucissement.
- Le résidu est alors rapporté aux forces du début du pas, jamais à celles
  rencontrées en route. Une itération lointaine ne peut pas le faire paraître
  petit.

**Pourquoi pas plus simple.** Sur 56 variantes de barre (2 à 64 éléments, 7
profils de température, 9 ou 36 pas) :

| Direction | Réussites | Résolutions par pas, au pire |
|---|---|---|
| Raideur élastique seule | 45 | 168 |
| Part 1e-6, sans minimum le long de la direction | 56 | 650 |
| Part 1e-2 avec minimum | 56 | 8,1 |
| Part 1e-3 à 1e-8 avec minimum | 56 | 5 |

Les efforts restent à moins de 5e-9 de la référence pour toute part entre 1e-2
et 1e-8 : la part ne règle que le nombre d'itérations. Ces essais ne sont pas
archivés. Le test `clamped_perfectly_plastic_bars_follow_the_return_mapping`
en garde l'essentiel.

**Limites.**

- En plasticité parfaite, la répartition de la déformation plastique entre
  éléments en série n'est pas unique. L'effort et les réactions le sont, et
  eux seuls sont vérifiés.
- Les grands déplacements avec tangente singulière échouent comme avant :
  l'énergie n'y est pas convexe.
- 144 variantes de plaques et de cubes (`TRI3`, `QUA4`, `QUA8`, `CUB8`) passaient
  déjà et passent encore. Leur tangente n'y devient jamais singulière.

## Preuves

```sh
cargo build --release --locked
python3 -B corpus/pasapas-statics/run.py --engine-cmd "$PWD/target/release/gibiane" \
  --evidence-dir /tmp/ps --archive /tmp/ps/results.json   # /tmp/ps doit exister
cargo test -p gibiane-interp --test pasapas_statics
```

| Entrées | Avant | Après |
|---|---|---|
| 23 variantes, dont 5 refus ([avant](../corpus/pasapas-statics/evidence/before.json), [après](../corpus/pasapas-statics/evidence/after.json)) | 5 | 23 |
| 48 cas thermo-mécaniques ([avant](../corpus/thermo-mechanical/evidence/results.json), [après](../corpus/pasapas-statics/evidence/thermo-mechanical-after.json)) | 45 | 48 |

Le code de sortie attendu est 2 (`BLOCKED`, pas d'oracle). Le moteur « avant »
est celui de `a00da91`, le moteur « après » celui de `745d770`. Le champ `git`
des archives donne le commit du corpus. sha256 des binaires : avant
`9086f0c5…`, celui de la campagne d'origine, après `dbb7121f…`. L'archive des 48
cas porte `sha256: null`, car `corpus/thermo-mechanical/run.py` lit une clé que le
harnais nomme `program_sha256`. Ce lanceur, en revue séparée, n'est pas modifié.

Refus vérifiés : charge à 1 + 1e-6, 1,01, 2 et 1001 fois la limite, barre entièrement
plastique poussée en son milieu à 2,01 fois la limite, mécanisme et charge
limite dépassée au premier instant.

## `DEPI` accepté sans résolution (corrigé après revue)

**Cause.** Quand la tangente est singulière à l'itération 0, la reprise avec la
part élastique consommait une itération sans rien résoudre. À l'itération 1, un
résidu de forces nul suffisait à accepter l'état. La barre à deux éléments,
écoulée puis étirée par `DEPI` = 1E-3, rendait `U` = 0 et `R` = -1,5 MN avec le
code 0, au lieu de 1E-3 et -0,7 MN.

**Correction.** Un pas n'est accepté qu'après une résolution dans ce pas, et si
toutes les conditions sont tenues : valeurs imposées, `BLOQ` nuls, bornes
unilatérales. La règle dépend de ce qui a été résolu.

| Test | Tolérance |
|---|---|
| État résolu dans le pas | arrondis de `with_gaps` et des bornes, 1e-10 fois la taille des termes, avec un plancher d'échelle |
| Rang 0 : sauter la résolution | aucune, les conditions sont tenues exactement |
| Avant la première résolution du pas : raccourcir la direction avec la part élastique | aucune |

Le plancher vaut 1e-6 fois la diagonale du maillage, soit un manque toléré de
1e-19 fois cette diagonale. Il sert là où tous les déplacements s'annulent (barre
chauffée tenue partout) et où il ne reste que du bruit, vers 1e-50. Appliqué
avant toute résolution, il perdait une valeur imposée : sur un maillage de 1e6,
`DEPI` = 5E-14 sur un segment de 1e-6 rendait `U` = 0 et `R` = 0 au rang 0, au
lieu de 5E-14 et 100 N.

Huit entrées `depi_*` et `neg_depi_*` s'ajoutent à `corpus/pasapas-statics`
([résultats](../corpus/pasapas-statics/evidence/after-depi.json),
[48 cas thermo-mécaniques](../corpus/pasapas-statics/evidence/thermo-mechanical-after-depi.json)).
Le lanceur officiel a répondu `blocked` (77) : références analytiques seules. Les
archives précédentes restent telles quelles.

## `DEPI` sur un `BLOQ` absent des blocages

**Cause.** Chaque `BLOQ` a son propre multiplicateur. `PASAPAS` lisait les
valeurs imposées condition par condition. Une valeur portée par un autre `BLOQ`
était perdue, et la condition tenue restait à zéro. `RESO` la refuse parce qu'il
assemble tout le second membre.

**Correction.** `check_imposed` (`crates/gibiane-fem/src/evolution.rs`) refuse
cette valeur avec le diagnostic de `RESO`, en thermique et en mécanique, à
chaque instant où le chargement est évalué, le premier compris.

| Valeur imposée sur | `RESO` et `PASAPAS` |
|---|---|
| un `BLOQ` tenu, son alias, ou un `BLOQ` tenu écrit deux fois | appliquée |
| un autre `BLOQ`, même sur la même inconnue, seul ou composé avec un tenu | refus |
| un autre `BLOQ`, valeur nulle ou de somme nulle | acceptée, sans effet |
| un de deux `BLOQ` tenus sur la même inconnue, l'autre à zéro | refus : conditions contradictoires |

**À savoir.**

- Un programme qui donnait un résultat faux s'arrête maintenant. C'est aussi le
  cas si la valeur n'est non nulle qu'au premier instant.
- Une valeur non nulle seulement entre deux instants calculés n'est pas vue,
  comme une force dans le même cas.
- `DIMP` sur un `BLOQ` de `BLOCAGES_THERMIQUES`, et l'inverse, sont refusés.
- `DYNE` sur matrices avance par les mêmes équations et refuse aussi. `DYNE` sur
  base modale ne passe pas par ce code et n'a pas été modifié.
- Le comportement de Cast3M reste inconnu : le lanceur officiel a répondu
  `blocked` (code 77) sur chaque entrée, avant le moteur.

```sh
python3 -B corpus/depi-other-bloq/run.py --engine-cmd "$PWD/target/release/gibiane" \
  --evidence-dir /tmp/depi --archive /tmp/depi/results.json   # /tmp/depi doit exister
cargo test -p gibiane-interp --test pasapas_depi
```

| Entrées | Avant | Après |
|---|---|---|
| 22 cas `DEPI`, dont 14 refus ([avant](../corpus/depi-other-bloq/evidence/before.json), [après](../corpus/depi-other-bloq/evidence/after.json)) | 8 | 22 |
| 48 cas thermo-mécaniques ([après](../corpus/depi-other-bloq/evidence/thermo-mechanical-after.json)) | 48 | 48 |
| 23 variantes statiques ([après](../corpus/depi-other-bloq/evidence/pasapas-statics-after.json)) | 23 | 23 |
| 10 cas W5 `--current` ([après](../corpus/depi-other-bloq/evidence/wave5-current-a42800f.json)) | non rejoués | 10 |

`run.py` vérifie le sha256 de chaque entrée avant et après le passage, et celui
du fichier donné au lanceur. Les huit cas valides passaient déjà : ils gardent
contre un refus trop large. Le premier passage après correction donnait 14
échecs, car le manifeste attendait `PASAPAS` là où le moteur écrit `PASA`. Seule
cette attente a changé. sha256 des binaires : avant `dbb7121f…`, après
`52a71f03…`. Le relevé d'origine des trois premières entrées reste dans
[results.tsv](../corpus/depi-other-bloq/evidence/results.tsv).

## Rejeu du moteur réuni

Les corrections ci-dessus, avec la règle du rang 0 exact, rejouées ensemble sur
le commit `8a445fc` (binaire `07a6ac9f…`) : 31 sur 31
([statique](../corpus/pasapas-statics/evidence/after-combined.json)), 48 sur 48
([thermo-mécanique](../corpus/pasapas-statics/evidence/thermo-mechanical-after-combined.json)),
22 sur 22 ([`DEPI`](../corpus/depi-other-bloq/evidence/after-combined.json)).
Le lanceur officiel a répondu `blocked` (77) sur chaque entrée : références
analytiques seules, aucune parité Cast3M. Les tableaux et empreintes qui
précèdent décrivent les moteurs de chaque branche.

# HHT-α : plusieurs inconnues couplées et pas non uniformes

**Aucune comparaison avec Cast3M : l'oracle est `BLOQUÉ`** (`docs/oracle-status.md`,
code 77 sur les 31 fichiers). Tout ce qui suit est un contrôle analytique du
schéma de ce moteur. Rien n'établit que Cast3M lise `HHT_ALPHA`, ni qu'il
traite les instants comme ici.

Ce travail étend le contrôle scalaire (commit `9165651`, en revue, non intégré
ici). Base du moteur : `a00da91`, non modifié.

## Modèle

Chaîne de trois barres A-B-C-D, A tenu : trois `UX` libres, masse consistante et
raideur couplées, amortissement `0,5 M + K/256` plus un amortisseur sur D.
Forces linéaires par morceaux en A, B et D, avec des ruptures à l'intérieur d'un
pas (`t = 11/128`, `37/128`) et sur des instants calculés. Déplacements et
vitesses initiaux non nuls. 20 pas de 1/64 à 4/64 s.

Schéma : `M a1 + (1+α) (C v1 + K u1) - α (C v0 + K u0) = (1+α) F1 - α F0 + r1`,
relations de Newmark, `β = (1-α)²/4`, `γ = 1/2 - α`, `r` nul hors de A. Les
forces sont prises aux deux bouts du pas, pas à `t0 + (1+α) h`.

Références : `generate.py` résout chaque pas pour l'accélération (60 chiffres),
`closed_forms.py` résout le système en `(u, v, a, r)` (50 chiffres) et la
solution continue par exponentielle de matrice. Les deux n'ont aucun code commun
et concordent à `1e-12`. Tolérances (`manifest.json`) fixées au commit `af6a081`,
avant toute exécution du moteur.

## Résultats

31 cas, `corpus/hht-coupled/`. Les 27 cas calculés sont dans les tolérances, les
4 refus donnent le diagnostic attendu.

- `α = 0`, `NEWMARK_BETA 0.25` + `GAMMA 0.5` et l'absence de réglage donnent les
  mêmes valeurs, à pas non uniformes.
- `u`, `v`, `a` des trois nœuds et la réaction en A suivent le schéma discret
  pour `α` = 0, -0,05, -0,1 et -1/3. La réaction est aussi recalculée à partir
  des seuls champs du moteur (ligne de A de l'équation ci-dessus).
- Un mauvais signe de `α` ou une force prise à `t0 + (1+α) h` sortent des
  tolérances : le corpus les distingue.

### Instants de sortie (comportement de ce moteur)

| `TEMPS_SAUVES` | Effet observé |
| --- | --- |
| instants déjà calculés | mêmes valeurs, rangs renumérotés |
| à `2^-36` s d'un instant calculé (seuil relatif `1e-9`) | confondu avec lui |
| entre deux instants calculés, ou après le dernier | **un instant calculé de plus** : la suite change |
| avant le premier instant | ignoré ; refus s'il ne reste aucun instant |
| à `2^-24` s après un instant calculé | un pas de 60 ns est ajouté (voir ci-dessous) |

`TEMPS_CALCULES` répété ou décroissant est refusé.

## Ce que l'observation scalaire devient

Comparaison à la solution continue en `t = 0,75`, forces en une seule rampe.
Ordres mesurés sur les références (la plus fine paire : 4096 et 8192 paires de
pas). Le moteur suit ces références jusqu'à 512 pas ; au-delà, il n'a pas été
exécuté.

| Grille | `α` | `u`, `v` | `a` à `t` | `a` et `r` à `t + α h` |
| --- | --- | --- | --- | --- |
| pas égaux ou alternés `h`, `2h` | 0 | 2 | 2 | (même date) |
| pas égaux | -0,1 et -1/3 | 2 | **1** | 2 |
| pas alternés `h`, `2h` | -0,1 et -1/3 | **1** | **1** | sous 2, irrégulier |

- À pas égaux, le décalage persiste avec plusieurs inconnues couplées : `a` et la
  réaction de `α < 0` se rapportent à `t1 + α h`.
- **Divergence reproductible : à pas alternés, `α < 0` perd un ordre** sur `u`,
  `v` et `a`, et la date `t + α h` ne le rend pas. `α = 0` reste d'ordre 2 sur
  la même grille. Le moteur et les deux références s'accordent : c'est le schéma
  à `β`, `γ` constants, pas un écart du moteur au schéma.
- Cause (développement limité, `h0` pas précédent, `h1` pas courant) : la mise à
  jour de `v` suppose `a0` daté de `t0 + α h1`, alors qu'il l'est de `t0 + α h0`.
  L'erreur locale vaut `(α/2 + α²) (h0 - h1) h1 ȧ`. Le rapport des erreurs sur
  `v` entre -1/3 et -0,1 (1,39) est celui de ce coefficient.
- Un changement de pas isolé ne fait qu'une erreur `O(h²)`. Quand le pas change
  à chaque fois, il y a `O(1/h)` erreurs, d'où l'ordre 1 (déduit ; seules les
  grilles du tableau sont mesurées).

### Conséquence pour une sortie demandée hors grille

En `t = 0,5 s` sur la grille irrégulière, nœud D :

| Instant ajouté | `α` | écart sur `u` (m) | sur `a` (m/s²) | sur `r` (N) |
| --- | --- | --- | --- | --- |
| `22/64 + 2^-24` s | 0 | -1,8e-8 | 5e-6 | 1e-5 |
| `22/64 + 2^-24` s | -0,1 | **2,6e-3** | **-1,17** (sur 106) | **-3,5** (sur 499) |
| `6/64` s | 0 | 8e-4 | 5,6 | -0,47 |
| `6/64` s | -0,1 | -2,2e-3 | 13,4 | 13,5 |

Avec `α < 0`, demander une sortie 60 ns après un instant calculé change donc les
résultats suivants de l'ordre de 1 %. Sur le cas étudié à `α = -0,1`, l'écart de
1,10 % sur l'accélération est un écart entre grilles (un pas ajouté), distinct de
l'erreur du moteur. Avec `α = 0`, l'effet est négligeable.

## Échecs conservés

`evidence/run1-metric-names.tsv` : la première exécution a comparé des noms de
métriques en majuscules (`uB_0`) que le harnais lit en minuscules. 27 cas en
`FAIL`, « metric missing ». Seuls les noms ont changé ; `run2.tsv` est
l'exécution suivante. Avant toute exécution du moteur, la seconde référence
avait aussi révélé que `generate.py` calculait la réaction avec les prédicteurs ;
corrigé avant le commit `af6a081`.

## Limites

- Linéaire, barres 1D, trois inconnues. Ni non-linéarité, contact, pas coupés par
  non-convergence, vitesses imposées, ni `DYNE`.
- Après un pas de 60 ns, l'écart du moteur à la référence monte à 6 % de la
  tolérance ; hors de ce pas court, il reste au plus à `5,3e-6` de la tolérance.
  Des pas plus courts ne sont pas couverts.
- La table des écarts hors grille vient des références, pas du moteur ; le moteur
  les suit sur les cas `hc_save_*`.

## Rejouer

```sh
cargo build -p gibiane-cli
python3 -B corpus/hht-coupled/generate.py
python3 -B corpus/hht-coupled/run.py --engine-cmd target/debug/gibiane \
  --engine-parse-only-flag --parse-only --evidence-dir target/hht-coupled-evidence  # code 2 attendu
GIBIANE_ENGINE=target/debug/gibiane python3 -B corpus/hht-coupled/test_hht_coupled.py
python3 -B corpus/hht-coupled/collect.py target/hht-coupled-evidence/<run> <nom>
```

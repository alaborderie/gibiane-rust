# Couplages thermo-mécaniques : preuves

Campagne du 24 décembre 2026 sur `couplings.thermo-mechanical` et
`couplings.multi-physics-PASAPAS`, puis nouvelle collecte le même jour après
revue. Le moteur n'a pas été corrigé (`crates/` identique à `db8b98d`). La
collecte archivée part du commit propre `8bd002c`. Binaire `gibiane 0.1.0`,
`rustc 1.99.1`, sha256
`9086f0c5e0836094a8a034acc297d76722e45053d820db5e385988694c3c8066`, écrit par
`run.py` dans `results.json` (`engine.sha256`).

Aucune comparaison avec Cast3M. Le lanceur officiel a été appelé sur les 48
entrées avant le moteur et a répondu `blocked` 48 fois (pas d'installation).
Les valeurs ci-dessous sont comparées à des formes closes et à un solveur 1D
écrit dans `generate.py`, sans code commun avec le moteur.

## Reproduire

```sh
cargo build --release --locked
python3 -B corpus/thermo-mechanical/run.py --engine-cmd "$PWD/target/release/gibiane" \
  --evidence-dir /tmp/tm --archive /tmp/tm/results.json
python3 -B corpus/thermo-mechanical/test_run.py
```

Sortie attendue aujourd'hui : code 1, trois cas `FAIL` (voir Écarts).
`run.py` refuse des `.dgibi` qui ne sortent pas de `generate.py`. Les valeurs
mesurées, les sha256 des entrées et le commit sont dans
[results.json](../corpus/thermo-mechanical/evidence/results.json). Les listings
bruts ne sont pas archivés.

Au rejeu, comparer `engine.sha256` à la valeur ci-dessus. Une empreinte
différente désigne un autre binaire. La reproductibilité du build d'une machine
ou d'un chemin à l'autre n'a pas été vérifiée.

## Ancienne preuve et transformation

L'archive d'origine reste dans Git :
`git show c0aa706:corpus/thermo-mechanical/evidence/results.json`. Elle
n'était pas du JSON strict (deux `Infinity`) et son `engine.sha256` valait
`null`, `run.py` lisant une clé que le harnais n'écrit pas. L'empreinte citée
alors dans ce document n'était donc pas attestée par l'archive. Elle n'y a pas
été recopiée.

`run.py` écrit désormais avec `allow_nan=False`. Une borne ouverte vaut `null`
(`"allowed": [1.8, null]`), de même qu'un rapport dont l'erreur au
dénominateur est nulle. Une mesure non finie fait échouer l'écriture. Le
fichier n'a pas été retouché à la main : les 48 entrées ont été rejouées. Le
manifeste (même sha256), les tolérances, les comptes et les 48 enregistrements
de cas, valeurs mesurées comprises, sont identiques à ceux de `c0aa706`.
Changent le commit, l'horodatage, les deux bornes et l'empreinte.

## Bilan

48 cas. 45 passent leurs assertions internes, 3 échouent, 0 compatible avec
l'oracle (48 `BLOCKED`). 330 des 333 valeurs mesurées sont dans la tolérance ;
les deux cas qui s'arrêtent avant la fin ne produisent aucune valeur et ne sont
pas dans ces 333.

| Groupe | Ce qui est vérifié | Cas | Échecs |
|---|---|---|---|
| Branche directe `EPTH`/`ELAS`/`BSIG`/`RESO` | dilatation libre (plan, déformation plane, 3D, barre), blocage et réactions, blocage uniaxial, refroidissement, gradient axial et transverse, maillage | 23 | 0 |
| `PASAPAS`, températures données | histoire à 8 pas avec passage sous zéro et retour, `TALPHA_REFERENCE`, gradient, plasticité parfaite | 7 | 3 |
| `PASAPAS`, températures calculées | rampe avec gradient (θ = 1 et 0,5), refroidissement, relaxation sinusoïdale, 2D stationnaire | 10 | 0 |
| Refus | `CHPOINT` sans `T` ou partiel, `ALPH` absent, `TEMPERATURES . 0` absent, `T` chargé avec un modèle thermique, contrainte initiale, reprise | 8 | 0 |

## Tolérances et invariants

Définis dans `generate.py` et `run.py`, inchangés depuis `5e5b33f`. Les
commentaires de ces fichiers et le manifeste les disent fixés avant la première
mesure. L'historique Git ne le prouve pas : `5e5b33f` est leur première trace,
et des corrections y avaient déjà suivi une première mesure.

- Branche directe : `rtol` 1e-9, une seule factorisation LDLt d'un problème
  dont la solution discrète est exacte. Écart relatif observé au plus 3e-14.
- `PASAPAS` : `rtol` 1e-8 avec `PRECISION` 1e-10. Au plus 9e-14.

Ces deux maxima portent sur les valeurs acceptées et excluent les références
quasi nulles (`|référence| ≤ 1e-6` fois l'échelle de la grandeur), pour
lesquelles un écart relatif n'a pas de sens et `atol` décide. Exemple :
`c_cooling`, `u1`, `u2`, `u4`, `u8`, déplacement au milieu nul par symétrie.
Le moteur rend environ 1e-36 m, la référence environ 1e-20 m, soit un écart
relatif proche de 1.
- `QUA4` sous gradient transverse : l'élément ne sait pas fléchir. Bornes
  `E ALPH G h` sur la contrainte et `ALPH G h²` sur la flèche, et chaque
  division de `h` par deux divise l'erreur par au moins 1,8. Observé : 2,00 à
  2,02 sur la contrainte, 3,56 à 3,84 sur la flèche. `QUA8` est exact.
- Barre bloquée, `T` quadratique : erreur sur la force en `h²`, rapport attendu
  4,00 ± 0,01, observé 4,000.
- Relaxation sinusoïdale contre la solution continue : Euler implicite d'ordre
  1 (rapports 1,96 à 2,02 pour [1,7 ; 2,3]), et ordre 2 en `h` avec `dt/h²`
  constant (3,95 à 4,26 pour [3,4 ; 4,6]).

## Écarts

Chacun se reproduit avec la commande ci-dessus.

1. **L'état initial n'est pas équilibré** (`p_history_tref50`). Avec
   `TALPHA_REFERENCE` différent de la température de départ, l'état de rang 0
   garde un déplacement nul. La barre libre porte alors 720 kN avec une
   réaction nulle, et la barre bloquée a la bonne contrainte mais une réaction
   nulle. Les rangs 1 à 8 sont exacts. La convention de Cast3M pour le rang 0
   n'est pas connue ici.
2. **Barre bloquée parfaitement plastique avec un nœud libre**
   (`p_plastic`, `p_plastic_sub4`). La contrainte atteint `SIGY` à t = 1,25.
   Le calcul s'arrête après ce seuil : « pas de convergence entre t = 1,25 et
   t = 1,25097… ». La solution existe
   (contrainte uniforme au seuil). La cause probable est la raideur tangente
   nulle au nœud intérieur (déduit, non instrumenté). Les deux cas à un
   élément, ajoutés après la première mesure comme diagnostic, suivent
   exactement le retour radial 1D en chauffe et en refroidissement.
3. **`DEPI` sur un autre objet `BLOQ`** : ignoré sans message. La première
   version de la rampe imposait la température avec
   `'DEPI' ('BLOQ' 'T' P1) 1.` alors que `BLOCAGES_THERMIQUES` contenait un
   autre `BLOQ` du même nœud. `PASAPAS` a rendu des zéros avec un code 0.
   L'erreur venait du cas, qui a été corrigé. Aucun cas archivé ne reproduit ce
   silence.

Corrections apportées au corpus après la première mesure, sans toucher aux
tolérances : la rampe ci-dessus, le mot attendu dans le refus
`neg_pasapas_partial_t` (le moteur refuse en nommant la température de
référence), et une erreur de clé dans `run.py`.

## Non exécutable ou non couvert

Ces points restent dans le périmètre des deux items et ne sont pas prouvés.

| Point | État |
|---|---|
| Route `THETA` / `THET` | opérateur absent du moteur (`crates/gibiane-interp/src/ops/mod.rs:205`), aucun cas écrit |
| Couplage retour mécanique vers thermique (dissipation, géométrie déformée) | `PASAPAS` calcule la température puis la structure, rien ne remonte ; aucun cas |
| Reprise d'un calcul `PASAPAS` | refusée (`neg_restart`) |
| Contraintes ou déformations initiales | refusées (`neg_initial_stress`) |
| Propriétés dépendant de la température | non essayé |
| Coques, orthotropie, axisymétrie, grands déplacements avec température | non essayé dans cette campagne |
| Comparaison Cast3M | `BLOCKED` sur les 48 cas |

## Proposition pour l'inventaire

Laisser les deux items à `implemented_unverified` tant que l'écart 1 et la
route `THETA` ne sont pas tranchés. La voie `EPTH` avec `PASAPAS` en petites
déformations élastiques est prouvée analytiquement et pourrait être isolée
comme telle. Cette campagne ne modifie pas l'inventaire.

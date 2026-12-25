# Changement de phase thermique

Traitement par bilan enthalpique dans `PASAPAS`. **Aucune comparaison avec
Cast3M : l'oracle est `BLOQUÉ`** (`docs/oracle-status.md`). Ce qui suit est la
lecture de ce moteur, sans crédit de compatibilité.

## Syntaxe acceptée

```
MO = MODE geometrie 'THERMIQUE' 'PHASE' ;
MA = MATE MO 'K' k 'RHO' rho 'C' c 'TPHA' temperature 'QLAT' chaleur ;
```

La suite est le calcul `PASAPAS` thermique habituel. `TPHA` est une constante
par sous-zone. `QLAT` est lue **par unité de masse** (J/kg) : la chaleur latente
volumique est `RHO * QLAT`. `PASAPAS` émet un avertissement qui le rappelle.

## Sources et limites des conventions

Consultées le 2026-12-24.

- Exemple d'entrée public, hors CEA : C. Laborderie, « Matériau à changement de
  phase », rapport de cours, Université de Pau,
  <https://clb.perso.univ-pau.fr/rdm/Intro_EF/Projets/MCP/rapport.pdf>
  (SHA256 `85dcb5e3dca9c05c8b49f9ed8aa7c86f0aa2e89a9ed9d847252c2938cd585a33`).
  Il donne `MODE ... 'THERMIQUE' 'PHASE'`, `'TPHA'`, `'QLAT'` et commente
  `QLAT` en J/kg. Il n'est ni copié ici ni repris dans le corpus, et rien ne
  prouve qu'il ait été exécuté sous cette forme.
- Notice publique `MATE`, §3.2,
  <https://www-cast3m.cea.fr/index.php?notice=mate&page=notices>. **Extrait
  indexé rapporté, non lu directement** : la revue indépendante du commit
  `3d99102` y relève `QLAT` massique et `TPHA` constante par sous-zone. Les
  recherches faites ensuite, le même jour, n'ont pas retrouvé cet extrait. La
  seconde revue indépendante, celle de `268d0ed`, a retrouvé un extrait indexé
  de `MATE` §3.2 donnant `QLAT` massique, là encore **sans lecture directe**.
  Il ne donne aucun crédit d'oracle.
- Guide public « La procédure PASAPAS » (2011), §2.1.4,
  <https://www-cast3m.cea.fr/html/Documentation_Cast3M/Pasapas.pdf#page=12>.
  **Extraits indexés, PDF non ouvert** : `MODE ... 'THERMIQUE' 'PHASE'`, puis
  `'TPHA' 28.` et `'QLAT' 0.3` dans `MATE`. Les extraits obtenus ne donnent pas
  d'unité.
- **Unités et noms divergents.** D'autres extraits indexés de `www-cast3m.cea.fr`
  donnent `QLAT` en J/m³ (notice `BIBLIO`, à côté d'entrées en J/kg), et
  l'exemple `phase2d` écrit `'TPHASE'`. Ces pages n'ont pas été lues
  directement (HTTP 403 lors d'un essai antérieur, non contourné). La lecture
  massique repose sur la notice `MATE` rapportée et l'exemple universitaire ;
  aucune exécution Cast3M ne la confirme. Si Cast3M lisait `QLAT` en J/m³, un
  même script donnerait ici une chaleur latente multipliée par `RHO`.
- Les mêmes résumés citent un modèle `'CHANGEMENT_PHASE' 'PARFAIT'` et des
  paramètres d'intervalle. Sa syntaxe complète n'est pas établie : non
  implémenté et refusé.
- `K` et `RHO` peuvent suivre la température (`EVOLUTION`), comme dans l'exemple
  public : voir [thermal-variable.md](thermal-variable.md), qui dit aussi ce qui
  empêche encore cet exemple de s'exécuter tel quel. `C`, `TPHA` et `QLAT`
  restent des constantes.

## Schéma

En chaque nœud, la fraction liquide `f` vaut 0 sous `TPHA`, 1 au-dessus, et
reste libre dans `[0, 1]` à `T = TPHA`. L'enthalpie nodale est
`C T + L f`, où `C` et `L` sont les intégrales de `rho c` et `rho QLAT`
condensées (`LUMP`). Le schéma en thêta porte sur cette enthalpie :
`Δ(C T + L f) / Δt` remplace le stockage sensible. L'état de chaque nœud est
trouvé par un ensemble actif (un nœud en cours de fusion est bloqué à `TPHA`,
sa réaction donne `Δf`), avec la règle du plus petit indice après 30 itérations.
Un pas qui traverse toute la transition ne perd donc pas de chaleur latente.

Dès qu'au moins un nœud porte une énergie latente positive (`QLAT > 0`), la
capacité de **tout** le modèle est condensée, zones de conduction ordinaire
comprises. La seule présence d'une zone `PHASE` ne suffit pas : avec `QLAT = 0`
partout, le calcul est la conduction ordinaire, capacité consistante incluse.

### Plusieurs `TPHA` à un même nœud

Des zones de `TPHA` différentes peuvent partager des nœuds. La capacité
condensée donne à chaque nœud une seule température `T` pour les parts de
matière de toutes ses zones, et leurs enthalpies s'ajoutent :
`C T + Σ L_k f_k`, avec un palier `(TPHA_k, L_k)` par température distincte.
Les zones de même `TPHA` sont sommées. Seules les énergies `L_k > 0` font un
palier : une zone à `QLAT = 0` n'en crée aucun, et `QLAT = 0` partout reste la
conduction ordinaire, quelles que soient les `TPHA`.

Chaque palier a sa fraction : 1 si `T > TPHA_k`, 0 si `T < TPHA_k`, libre si
`T = TPHA_k`. Un seul palier d'un nœud est donc partiel à la fois. L'ensemble
actif fait entrer un nœud dans ses paliers un par un, du plus bas à la fusion,
du plus haut à la solidification, et un même pas peut en franchir plusieurs
sans perdre de chaleur latente. L'ordre des zones dans `ET` ne change rien, à
l'arrondi des sommes près.

Limites : la fraction par zone n'est pas un résultat séparé, et le modèle
condensé ne décrit pas de saut de température à l'interface entre matériaux.
La position d'un front près d'une interface n'est résolue qu'à un élément près.

Le noyau (`gibiane_fem::Latent`, `Heat::set_latent`) accepte aussi une fusion
linéaire sur un intervalle `[solidus, liquidus]`. Aucune syntaxe Gibiane n'y
mène. Un intervalle ne peut pas partager son nœud avec une autre entrée : le
noyau le refuse.

## Refus et limites

- Température initiale exactement égale à l'une des `TPHA` à énergie latente
  positive d'un nœud : la fraction est inconnue, erreur. Partir légèrement au-dessus ou au-dessous.
- Température imposée égale à `TPHA` : le nœud garde sa fraction.
- Un nœud qui change de phase (énergie latente positive) n'accepte qu'un blocage simple de `T` (pas de
  relation, pas de `MAXI`/`MINI`).
- `PHASE` orthotrope, `PHASE` sur une convection ou un rayonnement, `RHO` ou `C`
  non positifs, `QLAT` négative ou absente : erreur.
- `TPHA` variable à l'intérieur d'une sous-zone : erreur.
- La fraction liquide n'est pas rendue dans la `TABLE` : aucun nom de résultat
  Cast3M n'est établi.
- La reprise d'un calcul n'existe pas (comme pour le reste de `PASAPAS`).
- Sur des éléments quadratiques ou très étirés, aucun principe du maximum n'est
  garanti ; le bilan d'énergie reste vérifié.

## Vérification

```sh
python3 -I corpus/phase-change/generate.py       # regénère entrées et manifeste
cargo test -p gibiane-fem --test phase
cargo test -p gibiane-interp --test phase_change
cargo build --release --locked
python3 harness/compare.py --manifest corpus/phase-change/manifest.json \
  --engine-cmd target/release/gibiane --engine-parse-only-flag --parse-only \
  --evidence-dir target/phase-change
```

Le harnais appelle d'abord `scripts/run_cast3m_oracle.sh` sur les mêmes
`.dgibi`. Sans Cast3M, le code de sortie attendu est 2 (`BLOCKED`).

Cas d'origine (`corpus/phase-change/`), références et tolérances fixées avant le
premier run :

| Cas | Référence | Tolérance |
| --- | --- | --- |
| `pc_melt`, `pc_freeze` | bilan d'enthalpie, source uniforme | 1e-6 K (exact à tout pas) |
| `pc_cross_melt`, `pc_cross_freeze` | un seul pas à travers la transition | 1e-6 K |
| `pc_stefan_n20/40/80` | Stefan à une phase (Neumann), `T(0.25)` à `t = 0.25` | `h/s` : un élément sur le front |
| `neg_pc_*` | cinq refus | diagnostic exact |

Le noyau vérifie en plus le bilan d'énergie pas à pas sur des `QUA4` et `TRI3`
étirés et déformés (1e-8), la complémentarité entre `f` et `T`, la position du
front de Stefan à `h` près et la convergence en temps.

Modèles mixtes (`PHASE` et conduction ordinaire), masses volumiques différentes
de 1, références calculées à la main :

- un pas implicite sur deux éléments : `TM = 5/34`, `TB = 1/17` (capacité
  consistante, `QLAT = 0` partout ou aucune zone `PHASE`) et `TM = 1/4`,
  `TB = 1/8` (capacité condensée) ;
- barre adiabatique : température finale tirée de la conservation de
  l'enthalpie (solide, en fusion, liquide), et bilan à chaque pas dans le noyau.

### Deux `TPHA` au même nœud

Corpus distinct `corpus/phase-multizone/`, références et tolérances fixées
avant son premier run. Barre de deux éléments, `rho c` de 3 et 2, `TPHA` 0 et 1,
conductivité 1e8 qui la garde uniforme, puissance au nœud partagé. La
température suit l'inverse de `H = 5 T + L1 [T > 0] + L2 [T > 1]`, à 1e-6 K.
Les combinaisons `QLAT` nulle ou positive (00, 01, 10, 11), en chauffage et en
refroidissement, en six pas puis en un seul, les deux ordres de `ET`, et un
refus à l'état initial.

```sh
python3 -B corpus/phase-multizone/generate.py
cargo test -p gibiane-fem --test phase_multizone
python3 -B corpus/phase-multizone/run.py --engine-cmd target/release/gibiane \
  --engine-parse-only-flag --parse-only --evidence-dir target/phase-multizone
```

`run.py` appelle `harness/compare.py` sans le modifier : Cast3M d'abord sur les
mêmes fichiers, code 2 (`BLOCKED`) sans lui. Le noyau vérifie en plus, avec des
capacités et des énergies recalculées depuis les longueurs d'élément, trois
paliers à un nœud : bilan à chaque pas pour les huit combinaisons de zones à
chaleur latente, courbe d'enthalpie exacte et longs pas sur des `TRI3` déformés
à quatre transitions.

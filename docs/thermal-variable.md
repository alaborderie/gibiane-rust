# `K` et `RHO` fonctions de la température

Conductivité et masse volumique données par une `EVOLUTION` de la température
dans `MATE`, pour la conduction de `PASAPAS`, avec ou sans `PHASE`. **Aucune
comparaison avec Cast3M : l'oracle est `BLOQUÉ`** (`docs/oracle-status.md`). Ce
qui suit est la lecture de ce moteur, sans crédit de compatibilité.

## Syntaxe acceptée

```
KT = EVOL 'MANU' 'T' temperatures 'K' valeurs ;
RT = EVOL 'MANU' 'T' temperatures 'RHO' valeurs ;
MA = MATE MO 'K' KT 'RHO' RT 'C' c ('TPHA' tm 'QLAT' l) ;
```

La seule source est l'exemple d'entrée universitaire public cité dans
[phase-change.md](phase-change.md) (C. Laborderie, Université de Pau, relu le
2026-12-24, même SHA256). Il écrit les deux noms, `'T'` puis `'K'` ou `'RHO'`.
Une autre forme n'est attestée nulle part : elle est refusée, noms absents
compris. Rien de cet exemple n'est copié ici ni dans le corpus.

L'un des deux paramètres peut rester constant, et chaque zone a ses propres lois.

## Physique

**Densité.** Le maillage est fixe et aucune matière ne le traverse. Une densité
qui change ferait pourtant entrer ou sortir de la matière. Ce moteur néglige la
chaleur que ce mouvement transporterait, et stocke `RHO(T) C dT` par unité de
volume. L'enthalpie est donc `H(T) = C ∫ RHO dT`, à laquelle s'ajoute
`RHO(TPHA) QLAT f` : la chaleur latente est absorbée à `TPHA`, avec la densité de
cette température. `H` ne dépend que de `T` et `f`, sans température de référence
à choisir, et un cycle rend exactement ce qu'il a pris. En contrepartie, la masse
d'un volume n'est pas conservée. Écrire `RHO(T) C T` à la place ferait dépendre
le résultat du zéro de l'échelle. `PASAPAS` avertit que cette convention n'est
pas vérifiée avec Cast3M.

**Interpolation.** Linéaire entre les points, exacte dans les intégrales de
`RHO` et de `K`. Une température solution hors de la table est refusée, à
l'instant initial comme ensuite. Rien n'est prolongé en silence. Pendant les
itérations, les valeurs extrêmes servent provisoirement au-delà.

## Schéma

- **Conduction.** Le flux vient de `Θ(T) = ∫ K dT`, prise aux nœuds de chaque
  zone et interpolée par les fonctions de forme. En régime permanent `Θ` est
  affine dans un mur, et des éléments linéaires donnent les nœuds exacts quelle
  que soit la table. Un moteur qui échantillonne `K(T)` aux points de Gauss
  diffère d'un terme en `h²`.
- **Stockage.** `H(T) - H(T précédent)` est intégré, sans capacité tangente dans
  le bilan. Il suit la règle existante : consistant sans chaleur latente,
  condensé pour tout le modèle dès qu'un nœud en porte.
- **Résolution.** Newton, avec un pas raccourci tant que le résidu ne décroît pas.
  La tangente n'est pas symétrique : GMRES, préconditionné par sa partie
  symétrique factorisée. Les branches solide, en fusion et liquide ne sont
  révisées qu'une fois Newton convergé. Un échec est une erreur, jamais un
  résultat.
- **Convergence.** Chaque nœud libre doit tenir dans `précision × ses propres
  puissances` (flux qui le traversent, stockage, sources), plus l'arrondi de leur
  somme. Un seuil global laisserait une grosse capacité, une chaleur latente ou
  une charge sur un appui masquer un autre nœud : il n'y en a pas.
- **Arrondi des températures.** Une température `f64` ne se règle qu'à une unité
  du dernier rang (ulp) près, et une ulp déplace `K |T| ε` de flux et
  `C |T| ε / dt` de stockage. Cet écart ne prouve rien par lui-même : là où `K`
  est grand, il couvre n'importe quel déséquilibre. Il n'est admis que si les trois
  conditions suivantes sont réunies :
  1. le résidu ne décroît plus du tout : passer de 17 W à 5 W est un progrès ;
  2. le pas de Newton recalculé à cet état déplace chaque nœud d'au plus 4 ulp de
     la plus grande température de son corps ;
  3. par conduction, ou par la part du stockage qu'ajoute une table raide, il
     reste à chaque nœud au plus `1e-5` de **ses propres** puissances. Loin des
     charges, le flux s'éteint sous l'arrondi et un nœud n'a plus de puissance à
     laquelle se comparer. Un nœud **sans charge**, et lui seul, peut donc laisser
     `1e-7` de la plus grande puissance d'un nœud libre du même corps, à ce pas ou
     avant (voir [Limites](#limites)). Un nœud à température imposée ne compte
     jamais, ni sa charge ni sa réaction, et il sépare les corps qu'il relie.

  Sinon le calcul est refusé (« pas de convergence »). Un départ posé sur un saut
  de `K` n'est donc jamais rendu comme solution.
- **Table.** Seul l'intervalle entre les températures de l'élément est lu : les
  valeurs non atteintes ne changent ni le résultat ni les seuils.
- Sans `EVOLUTION`, le chemin de calcul est celui d'avant. Une table plate donne
  la constante (vérifié à 1e-9).

## Refus

| Cas | Diagnostic |
| --- | --- |
| Température solution ou initiale hors de la table | `VALEUR`, « hors de la table » |
| `TPHA` hors de la table de `RHO`, avec `QLAT > 0` | `VALEUR`, « hors de la table » |
| Moins de deux points, températures non strictement croissantes | `VALEUR` |
| Valeur nulle, négative ou non finie | `VALEUR` |
| Abscisse autre que `'T'`, ordonnée autre que le paramètre, plusieurs courbes | `OPERANDE` |
| Même paramètre constant et variable sur une zone | `OPERANDE` |
| `C`, `H`, `TPHA`, `QLAT`, `K1`... en `EVOLUTION` | `NON DISPONIBLE` |
| Modèle orthotrope ou mécanique dans le même `MATE` | `NON DISPONIBLE` |
| Deux valeurs imposées différentes au même nœud (à 1e-10 près) | `BLOCAGES INCOMPATIBLES` |
| `RELA`, `MAXI` ou `MINI` sur `T` avec une loi variable | `NON DISPONIBLE` |
| `COND`, `CAPA`, `FLUX`... et opérations sur ce matériau | `NON DISPONIBLE` |

## `SAUV`

Le format est celui de ce moteur (`GIBIANE-SAUV-2`, texte), pas celui de Cast3M,
qu'il ne lit ni n'écrit. Il contenait déjà les courbes de matériau (`TRAC`) :
celles de `K` et `RHO` passent par le même enregistrement, sans changement de
version, et le calcul repris après `REST` est identique. Un fichier
`GIBIANE-SAUV-1` n'a pas de courbes et reste lisible. Un moteur antérieur lit
une archive qui contient ces courbes, mais y voit un paramètre absent.

## Ce qui empêche encore l'exemple public

Ses constructions ont été essayées une par une dans des entrées d'origine, sans
exécuter le script. La géométrie, `MATE` à lois variables, `PHASE`, la
convection par `TECO` et le `PASAPAS` complet passent, ainsi que `REDU`, `IPOL`,
`EVOL 'CHPO'`, `SOMM` et `INSE`. Restent :

1. `VARI 'NUAG' MODELE MATERIAU CHPOINT`, qui évalue le matériau à une
   température avant `COND`. L'opérateur n'existe pas ici. L'état initial de
   l'exemple en dépend : c'est le blocage principal.
2. `VECT` avec deux noms de composantes à la suite.
3. Le produit `RIGIDITE * CHPOINT`.
4. `@EXCEL1` avec un nom de fichier sans apostrophes. Elles ont pu être perdues
   dans la mise en page du document.

## Vérification

```sh
python3 -B corpus/thermal-variable/generate.py    # regénère entrées et manifeste
cargo test -p gibiane-fem --test varying
cargo test -p gibiane-interp --test thermal_variable
cargo build --release --locked
python3 -B corpus/thermal-variable/run.py --engine-cmd target/release/gibiane \
  --engine-parse-only-flag --parse-only --evidence-dir target/thermal-variable
```

`run.py` appelle `harness/compare.py` sans le modifier : Cast3M d'abord sur les
mêmes fichiers, code 2 (`BLOCKED`) sans lui. Références et tolérances viennent de
`closed_forms.py`, écrites avant les mesures :

| Cas | Référence | Tolérance |
| --- | --- | --- |
| `tv_rho_*`, `tv_phase_*` | enthalpie sous source uniforme, un pas ou plusieurs, cycle | 1e-6 K, exact à tout pas |
| `tv_zones_*` | deux lois et deux `TPHA` au même nœud, ordres de `ET` | 1e-5 K : `Q/K` et arrondi de `K T` |
| `tv_k_wall_*`, `tv_k_exchange_*` | `Θ` affine, échange en `H` | erreur d'un `K` échantillonné dans l'élément, en `h²` |
| `tv_mode_*` | `RHO C = K` : `Θ` suit l'équation linéaire, demi-sinus | deux fois l'erreur principale en `dt` et `h²` |
| `tv_stefan_*` | solution de Neumann pour `Θ` | un élément sur le front |
| `neg_tv_*` | huit refus | diagnostic exact |

La tolérance des murs vaut pour tout moteur, donc elle est large pour celui-ci.
Le test `steady_conduction_is_linear_in_the_integral_of_k` exige 1e-7 sur `Θ`.

Le noyau vérifie aussi le bilan d'enthalpie à chaque pas (1e-8 relatif), avec des
enthalpies recalculées depuis les tables. Les cas couvrent des `SEG2`, des `SEG3`
et des `TRI3` déformés, des pas de 0,05 à 1e6, et un contraste de 50 sur un
kelvin pour `K` et pour `RHO`.

## Limites

- **Conductances énormes : refus.** Quand une ulp de température déplace plus
  de `1e-5` des puissances du nœud, aucun champ `f64` n'équilibre le problème et
  `PASAPAS` refuse, même si la solution exacte existe. Exemple : `K` passant de 2 à `2^47`
  en 128 ulp sous 340 K, deux éléments sur 1 m, 400 W. Une ulp y vaut 16 W. Un `K`
  constant aussi grand, voisin d'une zone à table, est refusé de même. Des
  éléments plus fins augmentent la conductance et rapprochent de ce refus.
- **Nœud chargé : aucune tolérance liée au reste du corps.** Un nœud libre est
  chargé s'il reçoit un `Q` non nul pendant le pas, si petit soit-il, ou s'il
  appartient à une frontière d'échange ou de rayonnement (`theta < 1` : la charge
  du début du pas compte aussi). Seule la limite de `1e-5` de ses propres
  puissances vaut pour lui. Une charge de 3 W qu'aucun `f64` ne conduit est
  refusée, quelle que soit la puissance d'un autre nœud, présente ou passée.
  Contrepartie : une charge infime là où le flux s'éteint est refusée aussi, car
  l'arrondi la dépasse. Mesuré sur une bande de `K = 400` à 300 K : refus pour
  1e-9 W, calcul normal dès 1e-6 W.
- **Nœud libre sans charge : 1e-7 des puissances du corps.** Loin des charges, le
  flux s'éteint sous l'arrondi et le nœud n'a rien à quoi comparer son reste. Il
  peut donc laisser aussi `1e-7` de la plus grande puissance qu'un nœud libre du
  même corps a eue depuis le début du calcul. Cette puissance ajoute ce que le
  nœud reçoit et ce qu'il conduit, soit deux fois la charge en régime permanent.
  Limite restante : sur une conductance énorme, un flux qui *traverse* un nœud
  sans charge peut s'y perdre sans message. Mesuré : 3 W posés à un élément de là,
  dont 1,5 W arrivent au nœud, sont perdus si plus de 7,5 MW chargent un autre
  nœud libre du même corps, et refusés en deçà.
- **Échauffement inférieur à une ulp : perdu sans message.** Une température ne
  peut pas accumuler un échauffement par pas plus petit que l'écart entre deux
  `f64` voisins. L'état rendu est juste à quelques ulp près, mais la chaleur
  comptée est fausse de `RHO C` fois cet écart. Cela concerne `dt` très petit ou
  `RHO C` très grand, comme à matériau constant. Seule la part de densité au-dessus
  du minimum rencontré pendant le pas est soumise à la limite de `1e-5`.
- Le calcul à matériau entièrement constant garde son propre seuil d'arrondi,
  `16 ε K |T|` et `ε C |T| / dt` en norme, sans ces trois conditions.
- Pas de courbe pour `C`, ni de loi dépendant du temps ou d'un autre champ.
- La quadrature du stockage consistant n'est pas exacte dans un élément qui
  contient un point anguleux de la table de `RHO`. Le bilan reste fermé, avec
  l'enthalpie ainsi intégrée.
- Un matériau orthotrope variable, `COND` à température donnée et le flux d'un
  matériau variable (`FLUX`) attendent `VARI`.

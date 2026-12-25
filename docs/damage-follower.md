# Endommagement scalaire et chargements suiveurs dans `PASAPAS`

**Aucune comparaison avec Cast3M : l'oracle est bloqué** (code 77 sur chacun des
71 fichiers). Tout ce qui suit est un contrôle analytique de ce moteur. Le code
vient de la mécanique publiée, sans lecture du code du CEA ni d'un autre moteur.

## Endommagement de Mazars

```
MO = 'MODE' V 'MECANIQUE' 'ELASTIQUE' 'ENDOMMAGEMENT' 'MAZARS' ;
MA = 'MATE' MO 'YOUN' 30.E9 'NU' 0.2 'KTR0' 1.E-4 'ATRA' 0.9 'BTRA' 1.2E4
     'ACOM' 1.2 'BCOM' 2000. ('BETA' 1.06) ;
```

| Paramètre | Sens | Domaine |
|---|---|---|
| `KTR0`, ou `EPSD0` | seuil κ₀ de déformation équivalente | > 0 |
| `ATRA`, `BTRA` | adoucissement en traction | ≥ 0 |
| `ACOM`, `BCOM` | adoucissement en compression | ≥ 0 |
| `BETA` | exposant des poids, 1 par défaut | ≥ 1 |
| `YOUN`, `NU` | élasticité ; `NU` est exigé aussi pour `BARR` | > 0 ; ]-1, 0,5[ |

Une valeur non finie ou hors domaine est refusée : par `MATE` si elle est uniforme,
par `PASAPAS` si elle vient d'un champ ou si c'est `NU`. Un paramètre absent est
refusé par `PASAPAS`.

**Loi** (Mazars, 1984 ; Mazars et Pijaudier-Cabot, 1989), ε étant la déformation
moins la dilatation thermique :

- déformation équivalente `ε̃ = sqrt(Σ <εᵢ>₊²)` ;
- `Y = max(κ₀, max_t ε̃)` ;
- `Dᵢ(Y) = 1 - κ₀ (1 - Aᵢ)/Y - Aᵢ exp(-Bᵢ (Y - κ₀))`, en traction puis en compression ;
- `α_t = Σ <εᵢ>₊ ε_tᵢ / ε̃²`, où `ε_t` est la déformation élastique due aux
  contraintes effectives positives, et `α_c = 1 - α_t` ;
- `D = α_t^BETA D_t + α_c^BETA D_c`, jamais inférieur à sa valeur passée ;
- `σ = (1 - D) C ε`.

`D` ne change que si `ε̃` dépasse `Y`. Avec `BETA` = 1, `D = α_t D_t + α_c D_c`.

**Bornes.** La formule publiée peut dépasser 1 quand `A` > 1, et partir négative si
`A B κ₀ < A - 1`. Ici `D` reste entre 0 et `1 - 1e-6 κ₀/Y`. La contrainte restante
d'un point rompu vaut donc au plus un millionième du seuil, quelle que soit la
déformation. Un plafond constant, comme `D` ≤ 0,99999, garderait une raideur : une
force trop grande y trouverait un faux équilibre très loin.

Avec `BETA` > 1 et un état mixte, la formule publiée garde en plus la part
`1 - α_t^BETA - α_c^BETA` de la raideur, que rien ne rompt : 2,6 % en cisaillement
pour `BETA` = 1,06 et `NU` = 0,2. Loin du seuil, la contrainte remonte donc et peut
dépasser le pic, en petits comme en grands déplacements. Mesuré : 1,5 fois la charge
du pic en cisaillement est équilibrée à 0,55 % de déformation, soit 55 fois le seuil.
C'est la loi publiée, laissée telle quelle. Avec `BETA` = 1 cette part est nulle.

**Grands déplacements.** ε est la déformation de Green-Lagrange, σ la contrainte de
Piola-Kirchhoff 2 et λ l'étirement. L'effort vaut `N = SECT λ σ`. Quand `ATRA` < 1, la
contrainte résiduelle `(1 - ATRA) E κ₀` de la loi est constante : multipliée par λ, elle
portait n'importe quelle charge après un étirement suffisant. Une barre de 2 m
« équilibrait » 30 300 N, pour un pic de 30 000 N, en s'allongeant de 18,2 m. La part
restante est donc aussi divisée par l'étirement depuis le seuil :

```
1 - D = (1 - D_publié(Y)) sqrt((1 + 2 κ₀) / (1 + 2 Y))
```

En traction simple `λ = sqrt(1 + 2 ε)`, donc `N = SECT sqrt(1 + 2 κ₀) (1 - D_publié) E ε` :
la courbe des petites déformations, à une constante près. Après le pic, l'effort ne
remonte plus, quel que soit l'étirement, et une force au-delà du pic est refusée. Le
facteur vaut 1 au seuil, si bien que `D` y reste continu. Il s'écarte de 1 d'environ
`Y - κ₀` : 0,1 % à 0,1 % de déformation. Cette extension est propre à ce moteur ; Mazars
n'a publié la loi qu'en petites déformations, où rien ne change ici.

**Résultats.** `VARIABLES_INTERNES` contient `D` et `KAPP` (= Y).
`DEFORMATIONS_INELASTIQUES` n'existe que s'il y a aussi une zone plastique.

**Résolution.** La tangente est la dérivée exacte de la loi. Elle n'est pas
symétrique. Si Newton diverge, le pas est repris avec la raideur sécante
`(1 - D) C`, puis coupé en deux. Sans cette reprise, une plaque entaillée de 16 x 16
`QUA4` s'arrêtait juste avant la rupture (essai non archivé).

## Chargements suiveurs

Ces deux noms sont propres à ce moteur. Ils exigent `GRANDS_DEPLACEMENTS = VRAI`.

```
CH1 = 'CHAR' 'PSUI' P BORD EVOL ;      P : nombre, ou CHPOINT à une composante
CH2 = 'CHAR' 'FSUI' FORCES AXE EVOL ;  AXE : MAILLAGE d'un seul SEG2
TAB . 'CHARGEMENT' = CH1 'ET' CH2 'ET' ... ;
```

`PSUI` et `FSUI` sont des extensions du moteur, absentes de la notice de `CHAR`.
`'LIBRE'` y est refusé.

**`PSUI`** : pression normale au bord déformé, `f = -∫ p N n da`. Comme pour
`PRES 'MASS'`, une valeur positive pousse vers la matière, quelle que soit
l'orientation du bord. Le bord est celui d'éléments massifs (2D, axisymétrique, 3D).
En axisymétrique la circonférence est celle du rayon déformé. En contraintes planes
l'épaisseur est l'épaisseur initiale (`DIM3` de `CARACTERISTIQUES`).

**`FSUI`** : les forces, données dans la configuration initiale, tournent comme
`AXE`, dont les deux nœuds appartiennent au modèle. En 3D la rotation est la plus
petite entre les deux directions de `AXE` : elle ne suit pas une torsion autour de lui.

Avec `d` et `n` les directions initiale et actuelle, `c = d.n`, `w = d x n` et `s = |w|` :

```
c >= 0 :  R f = c f + w x f + w (w.f) / (1 + c)
c < 0  :  R f = c f + w x f + (1 - c) a (a.f),   a = w / s
```

Les deux formes sont égales ; la seconde évite `1 + c`, qui perd ses chiffres vers 180°.
`w` est calculé sans annulation. Le segment actuel est `(x_b - x_a) + (u_b - u_a)`, jamais
la différence des positions déplacées : une translation d'ensemble ne change donc aucun
chiffre, tant que les coordonnées initiales la supportent sans arrondi. De même pour les
faces `PSUI`. L'erreur qui reste vient de ces différences : environ 1e-16 / s sur l'axe `a`.
À 180° (`s` sous leur arrondi, vu en travers de `AXE`) l'axe n'est pas défini en 3D.
Convention : la normale à `AXE` la plus proche de Z, ou de X si
`AXE` est à moins de 26° de Z. Un demi-tour dans le plan XY garde ainsi la composante FZ.
La dérivée couvre toutes les composantes du déplacement, y compris hors du plan d'un
mouvement plan. Hors de ce plan elle croît comme 1 / s ; à 180° exactement elle n'existe
pas et l'axe est tenu fixe.

**Support écrasé.** Un segment `FSUI` ou une face `PSUI` dont la longueur ou l'aire
tombe à 1e-12 de sa valeur initiale, ou n'est plus un nombre fini, est une erreur. Pendant
les itérations le pas est coupé ; sans issue, `PASAPAS` s'arrête sur « pas de
convergence ... est ecrase ».

La dérivée du chargement par rapport aux déplacements entre dans la tangente.
Le solveur direct garde la partie symétrique et GMRES rétablit le reste. Avec un
`BLOQ MAXI` ou `MINI` la partie non symétrique est omise : plus d'itérations,
même équilibre. Dans tous les cas, l'état rendu vérifie l'équilibre à `PRECISION`.

## Cas vérifiés

`corpus/damage-follower` : 42 cas à référence fermée et 29 refus.
[Résultats](../corpus/damage-follower/evidence/results.json), avec le sha256 du
binaire et de chaque entrée.

| Cas | Référence |
|---|---|
| Traction : barre, `QUA4`, `TRI6`, `CUB8`, `QUA8` axisymétrique | `(1 - D(ε)) E ε`, pic, adoucissement |
| Cycles | sécante `(1 - D_max) E ε` à `D` constant, puis reprise au-delà de `ε_max` |
| Compression simple | `ε̃ = √2 NU \|ε\|` |
| Bitraction, bicompression, déformation confinée | `ε̃ = √2 ε`, `2 NU ε/(1-NU)`, `ε` |
| Traction-compression, et le même état en cisaillement | `α_t = 1/(1+NU)`, avec et sans `BETA` |
| Barre étirée jusqu'à 4,6 fois, grands déplacements | `sqrt(1 + 2 κ₀) (1 - D_publié) E ε` |
| Barre à moitié faible | la moitié saine se décharge, un seul effort |
| Barre tenue refroidie | déformation `-ALPH ΔT` |
| Force à 95 % du pic, en 1 et 10 pas | branche montante |
| Bloc sous pression suiveuse | contrainte de Cauchy `-p`, étirement fermé |
| Bloc sous pression morte | `a S = -p` |
| Barre articulée, bout levé de 30° et 60°, 2D et 3D | réaction `-F (cos θ, sin θ)` ; morte : `-F (1, tan θ)` |
| Barre retournée à 90°, 179°, 179,999999° et 180° en 3D | force tournée autour de Z, FZ intacte |
| Deux barres, force suiveuse ou morte | état choisi, puis force exacte ; morte : continuation |
| Console, `F L²/(E I)` = 4 | elastica, tolérance 5e-3 ; équilibre exact avec la section tournée |
| Console sous pression suiveuse | résultante `p` fois la corde tournée de 90°, exacte |

La tolérance est 1e-8 en relatif, plus 1e-8 de l'échelle du cas, sauf pour
l'elastica : la console est un solide plan et la référence une poutre
inextensible. Les tolérances ont été fixées avant la première exécution.
Après elle, trois attentes du manifeste ont changé, pas le moteur : la référence de
`dg_biaxial_compression` ignorait la borne sur `D` ci-dessus, et deux refus
nommaient mal la catégorie du diagnostic.

Refus : force au-delà du pic (de 1 + 1e-6 à 20 fois, et de 1,01 à 20 fois en grands
déplacements), segment suivi écrasé, paramètres hors domaine ou
absents, `ENDOMMAGEMENT` sans loi, suiveur sans grands déplacements ou en dynamique,
bord ou segment incorrect, pression au-delà de tout équilibre.

```sh
cargo build --release --locked
python3 -B corpus/damage-follower/run.py --engine-cmd "$PWD/target/release/gibiane" \
  --evidence-dir /tmp/df --archive /tmp/df/results.json   # /tmp/df doit exister
cargo test -p gibiane-interp --test damage --test follower
```

Le code de sortie attendu est 2 (`BLOCKED`). Le lanceur officiel passe avant le
moteur sur chaque fichier de cette campagne. Pendant la mise au point, le moteur a
aussi tourné seul.

## Limites

- **Dépendance au maillage.** La loi est locale : l'adoucissement se concentre
  dans une couche d'éléments et l'énergie dissipée diminue avec leur taille. Il n'y a
  ni longueur interne ni régularisation. Pour une structure, `BTRA` doit être
  ajusté à la taille des éléments.
- Il n'y a pas de pilotage par longueur d'arc. Sous déplacement imposé, un retour en
  arrière (snap-back) est franchi d'un saut.
- Après une bifurcation, l'état trouvé est un équilibre, pas forcément le seul ni un
  état stable.
- `D` est unique : une fissure refermée ne retrouve pas sa raideur, et un point
  rompu en traction l'est aussi en compression.
- Avec `ENDOMMAGEMENT`, `DYNAMIQUE` et `KTAN` sont refusés. `RIGI`, `SIGM` et `HOOK`
  donnent l'élasticité vierge, comme pour `PLASTIQUE`. Seuls `BARR` et les massifs
  sont acceptés.
- Un chargement suiveur est refusé en dynamique, par `TIRE` et par `DYNE`. `PSUI` ne
  charge ni barre ni coque. `FSUI` est refusé en axisymétrique.
- Un indice `SUIVEUR` dans la table n'est pas lu : il donne l'avertissement
  habituel « indice ignore ».
- Le domaine de Saint Venant-Kirchhoff reste celui des petites déformations. Les
  grands étirements du corpus vérifient les équations, pas un matériau.

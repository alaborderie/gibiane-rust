# Masses légères dans `DYNE` et `PASAPAS`

**Aucune comparaison avec Cast3M : l'oracle est `BLOQUÉ`**
(`docs/oracle-status.md`, code 77). Seuls des contrôles analytiques étayent ce
qui suit.

## Défaut corrigé

Une masse `m` sous une charge soudaine `F` part avec l'accélération `F / m`.
Pour `m = 2^-40` et `F = 400`, elle vaut 4e14, et `dt² a / 4` vaut 7e12 pour un
déplacement de l'ordre de 1. Le schéma calculait la vitesse en ajoutant ces
accélérations de signes opposés : il restait une erreur de l'ordre de 1e-3 sur
le déplacement, que l'amortissement transformait en force. Un pas de 0,25 avec
`K = 400` et `C = 8` donnait 0,734609 au lieu de 1,724138, puis le troisième pas
ne convergeait plus. L'annulation de grandes masses n'y était pour rien.

Trois calculs perdaient ainsi leurs chiffres :

- la vitesse, dans `DYNE` sur matrices et dans `PASAPAS` dynamique ;
- le produit `M a`, quand la masse est presque singulière sans qu'aucun de ses
  termes soit petit (barre oblique, termes 1 et `1 + 2^-40`) : même sans
  amortissement, le premier pas échouait ;
- le déplacement, dans `DYNE` sur base modale.

## Schéma

Le schéma de Newmark est le même, écrit autrement. Avec `d = u1 - u0` :

- `v1 = γ/(β dt) d + (1 - γ/β) v0 + dt (1 - γ/(2β)) a0` : le dernier facteur est
  nul pour l'accélération moyenne ;
- les forces d'inertie suivent leur propre récurrence,
  `p1 = M (d - dt v0)/(β dt²) - (1/(2β) - 1) p0`, et `p0` vient de l'équilibre
  initial, réactions comprises, au lieu de `M a0` ;
- `d` est cumulé pendant les itérations, et non obtenu par différence ;
- sur un mode, on résout le déplacement, puis l'accélération vient de
  l'équilibre.

La condition initiale ne change pas : `M a0 = F(0) - C v0 - K u0`. Le contrôle de
stabilité non plus.

## Ce que le schéma donne sur une masse légère

Sans masse, l'écart à l'équilibre est multiplié à chaque pas par
`-(k dt - 2c)/(k dt + 2c)`. Pour l'exemple, `u = 1,724138 ; 0,475624 ; 1,379720`.
L'alternance est celle du schéma d'accélération moyenne, stable mais sans
amortissement numérique : ce n'est pas la réponse physique d'une masse aussi
légère, que seul un pas plus court montre.

## Nombres écrits qui se compensent

`MASS UX 1.E16` et `MASS UX -9999999999999997.` laissent une masse de 3. `DYNE`
calculait avec 4, car le double de `9999999999999997.` est 9999999999999996, et
refusait `-9999999999999999.` au lieu de garder 1. Désormais les copies opposées
d'un même élément s'annulent avec les chiffres écrits, avant le contrôle de
stabilité et avant le schéma, qui reçoivent les mêmes matrices. Cela vaut pour la
raideur, la masse et l'amortissement (`AMOR k M` et `VISQ` compris), quels que
soient l'ordre et l'unité.

- Un terme calculé garde la valeur de son double, avec une borne de son erreur et
  le calcul dont il vient (voir `number-provenance.md`). S'il est ajouté puis
  retiré, il ne reste rien. Deux calculs différents de même double, comme
  `1.0000000000000002 ** 0.5` et `1. ** 0.5`, ne s'annulent pas : leur différence
  est inconnue. Les nombres écrits d'un ressort gardent en plus ce que leur double
  laisse, pour s'annuler aussi avec les termes calculés.
- Une racine carrée exacte d'une donnée, par `** 0.5` ou `SQRT`, est une donnée :
  `1.E14 ** 0.5` vaut le nombre écrit `1.E7`, `SQRT 100000020000001.` vaut
  `10000001.`. La racine est jugée sur les chiffres écrits, même si les doubles ne
  les portent pas, comme pour `0.01` ou `1.E32`. Une donnée qui n'est pas un carré,
  comme `(4.E16 + 1.)`, donne un terme calculé. Les autres puissances non entières
  restent calculées. Cette règle est dans `Real`, donc `VIBR` la suit aussi.
- Une masse, ou la matrice d'un pas `K + 2/dt C + 4/dt² M`, qui dépendrait à plus de
  1e-6 près de l'arrondi est refusée (`ne se distingue pas de l'arrondi`). C'est le
  cas de `(1.E32 + 1.) ** 0.5` contre `-9999999999999997.`, et d'une barre contre un
  ressort. Ces calculs donnaient avant un résultat, juste ou faux.
- Pour la matrice d'un pas, l'arrondi est comparé à ce qui reste une fois `K`, `C` et
  `M` additionnés exactement, et non à la somme de leurs tailles. Avec `M = 1` et
  `dt = 0.25`, une raideur calculée de -63,999999999 laisse 1e-9 : elle est refusée,
  alors qu'elle donnait un déplacement faux de 4e-6. Un pas trop proche de la limite
  de stabilité l'est donc aussi : pour une barre, à moins de 1e-9 environ en
  relatif. Une inconnue tenue par une relation n'est pas refusée pour autant.

## Limites

- Ce refus compare l'arrondi au plus grand terme restant de la ligne, sans les
  inconnues bloquées : il ne mesure pas le conditionnement de toute la matrice. Un ressort mou relié à une barre bien plus raide peut donc
  encore se perdre dans l'assemblage, qu'il vienne d'une annulation ou non.

- Une masse absente n'est acceptée que si rien ne charge cette inconnue au
  premier instant. Une masse écrite `MASS UX 0.` est refusée même sans charge
  (`masse incomplete`). Ces deux refus sont antérieurs.
- `HHT_ALPHA` non nul avec un amortissement et une masse légère donne des
  déplacements énormes (1,6e10 pour l'exemple avec `-0.1`). C'est le schéma :
  un calcul séparé à 80 chiffres donne les mêmes.

## Vérification

Références du corpus `corpus/newmark-dyne/` calculées deux fois à 80 chiffres,
sans le moteur : règle des trapèzes sur les vitesses dans `generate.py`,
définition de Newmark sur les accélérations dans `harness/analytical.py`. Le
harnais vérifie leur accord à 1e-12 près. Tolérance des mesures : 1e-8.

```sh
python3 -I corpus/newmark-dyne/generate.py        # regénère entrées et manifeste
python3 harness/compare.py --manifest corpus/newmark-dyne/manifest.json \
  --engine-cmd target/debug/gibiane --engine-parse-only-flag --parse-only \
  --evidence-dir target/newmark-dyne              # code 2 attendu : oracle BLOQUÉ
python3 -I corpus/newmark-dyne/replay.py apres=target/debug/gibiane
cargo test -p gibiane-interp --test nonlinear
```

| Cas | Objet |
| --- | --- |
| `nd_light_damped`, `_cancel` | l'exemple, sans et avec masses de ±1e20 qui s'annulent |
| `nd_light_free`, `_cancel` | le même sans amortissement |
| `nd_light_long` | 1000 pas |
| `nd_ordinary_*` | masse 1, annulation, petit pas |
| `nd_light_modal` | la même structure sur son mode |
| `nd_massless_ramp` | inconnue sans masse, charge en rampe |
| `nd_light_and_heavy` | masses `2^-40` et 1 couplées par l'amortissement |
| `nd_skew_free`, `nd_skew_damped` | masse couplée presque singulière |
| `nd_reaction` | réaction d'un appui chargé |
| `neg_nd_free_overshoot`, `neg_nd_free_damp_lost` | structures instables, toujours refusées |
| `neg_nd_loaded_without_mass`, `neg_nd_written_zero_mass` | masses nulles refusées |

`original/` garde les sept programmes de la première revue, octet pour octet, et
`evidence/` leurs résultats avant et après. Les cinq de la suivante sont dans
`numbers/original/`, et `numbers/evidence/` garde `decimal.tsv`, pour neuf
programmes, et `mixed.tsv`, pour les douze, avec les nombres écrits et calculés
mêlés.

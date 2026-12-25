# Diffusion de Fick

`MODE ... DIFFUSION` résout `CDIF ∂c/∂t = div(D grad c) + s`, en régime permanent
ou transitoire, avec les mots des notices Cast3M 2026. **Aucune comparaison avec
Cast3M : l'oracle est `BLOQUÉ`** (`docs/oracle-status.md`).

```
MO = MODE V DIFFUSION FICK (ISOTROPE | ORTHOTROPE) (éléments) (INCO primale (duale)) ;
MA = MATE MO KD d (CDIF c) ;
MA = MATE MO (DIRECTION V1 (V2)) KD1 d1 KD2 d2 (KD3 d3) (CDIF c) ;
```

- `FICK` et `ISOTROPE` sont les valeurs par défaut.
- `INCO` nomme la concentration (2 caractères au plus, `CO` par défaut) et sa duale
  (4 au plus, `Q` suivi de la primale par défaut). Un nom ne sert qu'à une paire
  dans un calcul, et la primale diffère de sa duale. Sont réservés les noms des
  inconnues et duales des autres physiques (`T`, `Q`, `UX`, `FX`, `RX`, `MX`, `P`,
  `LX`, `FLX`...) et ceux des chargements (`CIMP`, `FLUX`, `SOUR`, `TIMP`, `DIMP`,
  `MECA`, `FORC`, `PRES`, `PSUI`, `FSUI`, `TE`, `TECO`, `TERA`, `TRAY`, `THER`, `BLOD`,
  `MODE`, `MATE`) et les mots de `CHAR` (`LIE`, `LIBR`, `TRAN`, `ROTA`, `TRAJ`, `MAIL`,
  `RIGI`). `MODE` ou `REST` doit précéder un `BLOQ` sur un nom choisi.
- Éléments : `SEG2`, `SEG3` en dimension 1 ; `TRI3`, `QUA4`, `TRI6`, `QUA8` en plan et
  en axisymétrie ; `TET4`, `PYR5`, `PRI6`, `CUB8`, `TE10`, `CU20` ; `BARR` sur `SEG2` en
  plan et en 3D, avec `SECT`.
- `KD`, `KDi` et `CDIF` sont finis et strictement positifs. Ce sont des nombres, ou
  des `MCHAML` d'une composante.

## Opérateurs

| Opérateur | Résultat |
|---|---|
| `COND` | `∫ ∇Nᵀ D ∇N dV` |
| `CAPA`, `LUMP` | `∫ CDIF Nᵀ N dV`, consistante ou condensée |
| `BLOQ`, `DEPI`, `REAC` | concentrations imposées et quantités entrantes aux appuis |
| `FLUX`, `SOUR` | débit d'un flux de bord entrant, d'une source en volume, sous le nom de la duale |
| `GRAD` | `CO,X`, `CO,Y`, `CO,Z` |
| `SIGM` | flux `-D grad c`, sous les noms `QX`... déjà donnés à celui de chaleur (propre à gibiane) |

`FLUX` et `SOUR` demandent un modèle d'une seule espèce.

## `PASAPAS`

| Indice | Contenu |
|---|---|
| `BLOCAGES_DIFFUSIONS` | `RIGIDITE` des concentrations tenues |
| `CONCENTRATIONS . 0` | état initial, obligatoire si `CDIF` est donné |
| `CHARGEMENT` | `CIMP` (de `DEPI`) ; `QCO`, ou le nom de la duale, pour ce que donnent `FLUX`, `SOUR` et `FORC` |
| `RELAXATION_THETA` | de 1/2 (Crank-Nicolson) à 1 (Euler implicite, par défaut) |
| `CONCENTRATIONS`, `REACTIONS_DIFFUSIONS` | résultats à chaque temps sauvé |

Un chargement ne contient que la composante qu'il nomme : `CIMP`, les valeurs
imposées (`FLX`, de `DEPI`) ; le nom d'une duale, cette duale seule. Toute autre
composante est refusée. `QCO` vaut pour la duale choisie par `INCO` si le modèle n'a
qu'une espèce ; avec plusieurs, prendre le nom de la duale de chacune. Les séries de
`CHAR` (deux `TABLE`, ou `LISTREEL` et `LISTCHPO`) suivent la même règle champ par champ.

Le schéma est celui de la conduction linéaire. Sans `CDIF`, chaque temps est un
régime permanent. Les réactions sont les débits moyens du pas ; celles du rang 0
sont nulles.

Une espèce ne dépend ni de la température ni des autres : un modèle peut réunir
`THERMIQUE` et plusieurs espèces, chacune résolue exactement comme si elle était
seule. Deux espèces sur les mêmes éléments ne peuvent pas avoir des `KD`
différents dans un même `MCHAML`, où une composante n'a qu'une valeur : faire
deux calculs.

La notice ne donne pas de chargement `SOUR`, et réserve `FLUX` à la consolidation :
ces deux **noms de chargement** sont refusés pour une espèce. (`FLUX` reste celui de la
chaleur si le modèle réunit `THERMIQUE`.) Le résultat
des opérateurs `FLUX` et `SOUR` se donne sous `QCO`.

## `SAUV`

Le modèle garde ses deux noms, et une matrice ceux de ses inconnues, même
archivée sans son modèle. La physique prend un code nouveau (13), les anciens ne
changent pas et les archives antérieures restent lisibles. Une version antérieure
du moteur ne lit pas une archive de diffusion.

## Refus

- `ANISOTROPE` et `ADVECTION`, que la notice décrit ; `SORET` et `UTILISATEUR`, qu'elle
  ne donne pas pour `DIFFUSION` ; `KD` ou `CDIF` en `EVOLUTION`.
- Coques `COQ*`, joints `JOI1`, éléments `QUAF`, `PR15`, `PY13`, `POI1`, `SEG3` hors de la
  dimension 1, lignes en axisymétrie, `ORTHOTROPE` sur une ligne, mode `FOUR`.
- `PASAPAS` avec `MECANIQUE` ou `POREUX`, et `DYN_NL` ; tout `CHARGEMENT` d'un autre nom,
  dont `BLOD`, `MODE` et `MATE`, que la notice admet.
- Les indices que `PASAPAS` ne connaît pas (`CTOL`, `CAPACITE_CONSTANTE`,
  `CONDUCTIVITE_CONSTANTE`...) sont ignorés avec un avertissement, comme avant.

## Preuve

`corpus/diffusion/` contient 42 calculs et 37 refus. Les références viennent de
`closed_forms.py`, jamais du moteur.

- Permanent : profils linéaires, bilinéaires et quadratiques en 1D, 2D et 3D,
  isotropes et orthotropes (axes tournés compris), flancs isolés, deux couches,
  anneau logarithmique et son ordre 2.
- Transitoire : premier mode, contre la solution exacte des équations discrètes
  (1e-9) et contre l'exponentielle ; ordre 1 d'Euler ; marche en série de Fourier et
  en `erfc` (1e-3, erreur de la méthode) ; remplissage à flux constant.
- `SAUV` et `REST`, avec reprise du transitoire depuis le champ relu.

`TET4` n'est exact sur le profil quadratique qu'aux nœuds du maillage régulier du
cas. Un nombre infini ou indéfini est arrêté par l'arithmétique du langage avant
`MATE` ; le contrôle propre à `MATE` est couvert par un test unitaire.

```sh
cargo build --release --locked
python3 -B corpus/diffusion/run.py --engine-cmd "$PWD/target/release/gibiane" \
  --evidence-dir /tmp/df --archive /tmp/df/results.json   # /tmp/df doit exister
cargo test -p gibiane-interp --test diffusion
```

Le code de sortie attendu est 2 (`BLOCKED`) : chaque cas appelle d'abord l'oracle,
qui répond `BLOCKED` (code 77). Aucune parité n'est annoncée.

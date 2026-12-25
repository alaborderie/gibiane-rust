# Viscoélasticité linéaire

`PASAPAS` intègre deux lois de fluage linéaire isotrope, avec les mots et les
paramètres des notices Cast3M 2026 (`mode.notice`, `mate.notice`).

```
MO = MODE V MECANIQUE ELASTIQUE ISOTROPE FLUAGE MAXWELL ;
MA = MATE MO YOUN 1000. NU 0.3 EM0 400. EM1 600. TR1 2. ;

MO = MODE V MECANIQUE ELASTIQUE ISOTROPE FLUAGE KELVIN ;
MA = MATE MO YOUN 1000. NU 0.3 YF1 1500. TF1 2. ;
```

| Loi | Paramètres | Réponse |
|---|---|---|
| `MAXWELL` | `EM0`, puis `EMi` `TRi` | `E(t) = EM0 + Σ EMi exp(-t/TRi)` |
| `KELVIN` | `YOUN` (ressort isolé), puis `YFi` `TFi` | `J(t) = 1/YOUN + Σ (1 - exp(-t/TFi)) / YFi` |

Cast3M n'a pas de mot `VISCOELASTIQUE` : il est refusé, comme toute autre loi
`FLUAGE`. Les lois `VISCOPLASTIQUE` sont dans `viscoplasticity.md`.

## Modèle

Le coefficient de Poisson est constant. La loi agit donc sur les déformations
par la matrice élastique `D1` de module unité, la même pour les barres, les
contraintes et déformations planes, l'axisymétrie et les massifs.

- Maxwell, avec `e = D1 ε`, `h` le pas et `x = h/TRi` :
  `q_i ← exp(-x) q_i + EMi (1 - exp(-x))/x Δe` et `σ = EM0 e + Σ q_i`.
  C'est exact si la déformation est linéaire entre les temps calculés.
- Kelvin : chaque cellule vérifie `TFi c' + c = D1⁻¹ σ / YFi`, intégrée
  exactement pour une contrainte linéaire entre les temps calculés.

La matrice tangente est celle du schéma : `(EM0 + Σ EMi γ_i) D1`, avec
`γ_i = (1 - exp(-x))/x`, ou `D1 / (1/YOUN + Σ (1 - γ_i)/YFi)`.

Hors de ces hypothèses (fluage d'un Maxwell, relaxation d'un Kelvin), le schéma
est d'ordre 2 en temps.

## Temps

- Le premier état est la réponse instantanée : un chargement non nul au premier
  temps est un échelon. Pour une rampe, partir de zéro.
- Les coudes d'un `EVOL` doivent figurer dans `TEMPS_CALCULES` pour que la
  réponse soit exacte.

## Sorties

- `CONTRAINTES` : contrainte totale.
- `DEFORMATIONS_INELASTIQUES` : déformation totale moins la déformation élastique
  `D1⁻¹ σ / YOUN`.
- `VARIABLES_INTERNES` : `B1..`, `B2..`, suivis du suffixe de la composante
  (`B1XX`, `B1SS` pour une barre) : contraintes de branche de Maxwell, ou
  déformations de cellule de Kelvin. Ces noms sont propres à gibiane.

`SAUV` et `REST` gardent la loi du modèle. L'état interne d'un calcul ne se
reprend pas : `PASAPAS` refuse un état initial.

## Choix propres à gibiane, non vérifiés sur Cast3M

- De 1 à 8 branches ou cellules, numérotées sans trou. La notice en demande au
  moins 4 pour `MAXWELL` et 3 pour `KELVIN`.
- Pour `MAXWELL`, `YOUN` doit valoir `EM0 + Σ EMi` à 1e-6 près. `RIGI`, `SIGM` et
  `HOOK` s'en servent : ils donnent la réponse instantanée.
- `EMi`, `TRi`, `YFi`, `TFi` et `YOUN` sont strictement positifs, `EM0` est positif
  ou nul (nul : la contrainte se relaxe entièrement), et `-1 < NU < 0.5`.

## Refus

`FLUAGE` avec `ORTHOTROPE`, `PLASTIQUE` ou `ENDOMMAGEMENT`, sur une poutre, une
coque, un modèle `POREUX` ou en mode `FOUR` ; `VISQ` sur un matériau qui flue ;
`DYNAMIQUE`, `GRANDS_DEPLACEMENTS`, `KTAN` ; un paramètre qui varie avec la
température. En quasi statique, `AMORTISSEMENT` reste refusé.

## Preuve

`corpus/viscoelasticity/` : relaxation et fluage sous échelon en barre,
contraintes planes, déformations planes, axisymétrie et 3D ; 4 branches ; rampes
à deux vitesses ; cycles de charge et travail dissipé ; recouvrance ; refus. Les
références viennent de l'intégrale héréditaire (`closed_forms.py`), pas du schéma
du moteur. Aucun Cast3M n'est installé : l'oracle répond `BLOCKED` (code 77) et
aucune parité n'est annoncée.

```sh
cargo build --release --locked
python3 -B corpus/viscoelasticity/run.py --engine-cmd "$PWD/target/release/gibiane" \
  --evidence-dir /tmp/ve --archive /tmp/ve/results.json   # /tmp/ve doit exister
cargo test -p gibiane-interp --test viscoelasticity
```

Le code de sortie attendu est 2 (`BLOCKED`).

`verification_Cast3M/visco2d.dgibi` ne relève pas de ces lois : il demande
`VISCOPLASTIQUE VISCODD`, viscoplasticité endommageable, et reste refusé à son
`MODE`.

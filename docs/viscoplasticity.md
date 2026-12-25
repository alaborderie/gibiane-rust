# Viscoplasticité isotrope

`PASAPAS` intègre deux lois `VISCOPLASTIQUE`, avec les mots et les paramètres des
notices Cast3M 2026 (`mode.notice`, `mate.notice`).

```
MO = MODE V MECANIQUE ELASTIQUE ISOTROPE VISCOPLASTIQUE PARFAIT ;
MA = MATE MO YOUN 1000. NU 0.3 SIGY 1. K 20. N 3. ;

MO = MODE V MECANIQUE ELASTIQUE ISOTROPE VISCOPLASTIQUE CHABOCHE ;
MA = MATE MO YOUN 1000. NU 0.3 SIGY 1. K 20. N 3. A 1.5 C 400. B 100. Q 0.5 ;
```

Tous les paramètres d'une loi sont à donner. `YOUN`, `K` et `N` sont strictement
positifs, `SIGY`, `A`, `C`, `B` et `Q` positifs ou nuls, et `-1 < NU < 0.5`. Hors
de ces limites, ou si une valeur n'est pas finie : erreur `VALEUR`.

## Équations

`J` est la contrainte équivalente de von Mises, `s` le déviateur.

| | `PARFAIT` | `CHABOCHE` |
|---|---|---|
| Surcontrainte | `F = J(s) - SIGY` | `F = J(s - X) - SIGY - R` |
| Vitesse | `p' = <F/K>^N` | `p' = <F/K>^N` |
| Écoulement | `EP' = 3/2 p' s / J(s)` | `EP' = 3/2 p' (s - X) / J(s - X)` |
| Cinématique | | `X = 2/3 A C a`, `a' = EP' - C a p'` |
| Isotrope | | `R = B Q q`, `q' = (1 - B q) p'` |

En traction, `X` sature à `A` et `R` à `Q`. `C = 0` ou `A = 0` supprime `X` ;
`B = 0` ou `Q = 0` supprime `R`.

## Schéma

Euler implicite pour l'écoulement et `X`, solution exacte en `p` pour `R`. Il
reste une équation scalaire, écrite en `ln F`, à racine unique dans un intervalle
connu d'avance : Newton, avec dichotomie de secours. La matrice tangente est la
dérivée exacte du schéma ; celle de `CHABOCHE` n'est pas symétrique.

`B` et `C` vont de 0 aux plus grands nombres représentables : `1/B` et `1/C` ne
sont calculés que si le pas sature la variable.

Sans contrainte ni seuil (`SIGY = 0`, `R = 0`), la tangente est la limite du schéma.
Pour `N = 1`, le module d'une barre est `1/(1/E + 1/(K/h + A C + B Q))`, avec `h` le
pas. Pour `N > 1`, il est élastique. Pour `N < 1`, le terme `K/h` disparaît ; sans
écrouissage la limite est nulle, et la matrice élastique est gardée pour que le
système reste soluble. Si `X` n'est pas nul, sa restauration, non dérivable en ce
point, est omise.

Pour `N < 1` sans seuil, presque toute la contrainte élastique se relaxe dans le pas :
avec `E = 1000`, `K = 20`, `N = 0.25` et `1e-3` de déformation en 1 s, il reste `2e-11`
sur 1. Les forces sont alors des différences de termes bien plus grands. La contrainte
qui reste est donc tirée de la loi d'écoulement plutôt que de cette différence, sauf la
pression. L'équilibre est accepté à `PRECISION` près. Sans aucune force appliquée, il
l'est aussi à l'arrondi de ces termes, estimé d'après les déformations seules : un
mouvement d'ensemble n'y ajoute rien.

Une force appliquée n'est jamais négligée ainsi. En déformation plane, en axisymétrie et
en 3D, la pression n'est connue qu'à `E` fois l'arrondi des déplacements, soit environ
`1e-16 E u` : le calcul s'arrête sur « pas de convergence » si `PRECISION` fois les forces
est en dessous, par exemple pour une contrainte de `1e-6` avec `E = 1e12`. Une pièce
presque relaxée, sans force mais déplacée bien plus qu'elle n'est déformée, peut
s'arrêter de même.

- Le schéma est d'ordre 1 : diviser le pas par deux divise l'erreur par deux. Il
  est exact à contrainte constante sans écrouissage, et en régime permanent.
- Le premier état est la réponse instantanée, élastique : un chargement non nul
  au premier temps est un échelon.
- En contraintes planes, la déformation d'épaisseur annule `SMZZ` à chaque point.

## Sorties

- `CONTRAINTES`, `DEPLACEMENTS`, `REACTIONS`.
- `DEFORMATIONS_INELASTIQUES` : `EP`, épaisseur comprise.
- `VARIABLES_INTERNES` : `EPSE` (`p`). Pour `CHABOCHE`, aussi `QQ` (`q`), `AXX`...
  (`a`) et `EIXX`... (`EP`). Le suffixe est celui de la composante de
  déformation : `ARR` en axisymétrie, `ASS` pour une barre.

`SAUV` et `REST` gardent la loi du modèle (codes 9 et 10 ; les archives
antérieures se relisent). `PASAPAS` refuse un état interne initial.

## Domaine

Barres et massifs que `PLASTIQUE` accepte, en contraintes ou déformations planes,
axisymétrie et 3D, en petits déplacements et quasi statique. Les températures
données par `CHARGEMENT` dilatent la structure.

## Choix propres à gibiane, non vérifiés sur Cast3M

- `PARFAIT` : pris à la lettre, le texte de la notice donne `p' s / J(s)`, sans le
  facteur `3/2`. Il est ajouté ici, comme dans l'équation de `CHABOCHE`, pour que
  la vitesse en traction soit `((s - SIGY)/K)^N`. Sans lui, elle en serait les deux
  tiers.
- Les cisaillements de `a` et de `EIXY` sont des distorsions (`2 EPS_xy`), comme
  `GAXY`. La notice ne le précise pas.
- La notice ne nomme pas les variables internes de `PARFAIT` : `EPSE` est repris de
  `CHABOCHE`.

## Refus

- `NON DISPONIBLE`, par leur nom : `GUIONNET`, `ONERA`, `OHNO`,
  `MERIC_CAILLETAUD`, `VISCODOMMAGE`, `POUDRE_A`, `DDI`, `KOCKS`, `NOUAILHAS_A`,
  `NOUAILHAS_B`, `VISK2`, `VISCOHINTE`, `MISTRAL`, `GATT_MONERIE`, `UO2`,
  `VISCODD`, `SYCO1`, `SYCO2`, `FLUENDO3D`, `ENDO3D`, `INCLUSION3D`, `BETON_THM`, et
  le groupe `VISCO_EXTERNE`.
- Poutres, coques, `QUAF`, `POREUX`, mode `FOUR`, `DYNAMIQUE`,
  `GRANDS_DEPLACEMENTS`, `KTAN`, paramètre qui varie avec la température.
- `THERMIQUE` sur le même maillage dans le même `PASAPAS` : `K` et `C` y nomment
  deux paramètres. Donner les températures par `CHARGEMENT`.
- Avec `PLASTIQUE`, `FLUAGE`, `ENDOMMAGEMENT` ou `ORTHOTROPE` : contradiction.

`verification_Cast3M/visco2d.dgibi` demande `VISCODD` et reste refusé.

## Preuve

`corpus/viscoplasticity/` : fluage, relaxation, vitesse imposée, élasticité,
cisaillement, états confinés et hydrostatiques, écrouissages, cycles, archive,
refus. Les références sont les solutions exactes des équations différentielles
(`closed_forms.py`), pas celles du schéma. Les tests unitaires comparent la matrice
tangente à des différences centrées, à `1e-8` du module d'Young. Aucun Cast3M n'est
installé : l'oracle répond `BLOCKED` (code 77) et aucune parité n'est annoncée.

```sh
cargo build --release --locked
python3 -B corpus/viscoplasticity/run.py --engine-cmd "$PWD/target/release/gibiane" \
  --evidence-dir /tmp/vp --archive /tmp/vp/results.json   # /tmp/vp doit exister
cargo test -p gibiane-interp --test viscoplasticity
```

Le code de sortie attendu est 2 (`BLOCKED`).

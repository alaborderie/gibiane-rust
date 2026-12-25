# Schéma HHT-α (`HHT_ALPHA` dans `PASAPAS`)

**Aucune comparaison avec Cast3M : l'oracle est `BLOQUÉ`** (`docs/oracle-status.md`,
code 77). Tout ce qui suit est un contrôle analytique. Rien n'établit non plus
que Cast3M lise un indice `HHT_ALPHA` : ce nom est celui de ce moteur.

## Convention vérifiée

`M a1 + (1+α) (C v1 + K u1) - α (C v0 + K u0) = (1+α) F1 - α F0`, avec les
relations de Newmark, `β = (1-α)²/4`, `γ = 1/2 - α`, `α` dans `[-1/3, 0]`, et
`M a0 = F0 - C v0 - K u0`.

Sources publiques lues le 2026-12-24 (SHA256 du fichier reçu) :

| Source | Ce qu'elle dit | SHA256 |
| --- | --- | --- |
| Negrut et al., [ANL P1278](https://www.mcs.anl.gov/papers/P1278.pdf), éq. (4) à (6) | la même équation, `β`, `γ`, `α` dans `[-1/3, 0]` ; force prise à `t0 + (1+α) h` | `953df164…64976b` |
| Gavin, [CEE 541](https://people.duke.edu/~hpgavin/StructuralDynamics/NumericalIntegration.pdf), éq. (31) à (34) | `α` de signe opposé, dans `[0, 1/3]` ; force `(1-α') F1 + α' F0` | `93590d2d…ea63e8c3` |
| [CSI ETABS](https://docs.csiamerica.com/help-files/etabs/Menus/Define/Load_Cases/Time_History_Cases/Time_Integration_Parameters_Form.htm) | `α` entre 0 et -1/3 ; 0 donne l'accélération moyenne | `76bf2010…acfdc448` |

Pièges de signe :

- OpenSees écrit `α_os = 1 + α` (`α_os` dans `[2/3, 1]`, 1 pour Newmark).
- Gavin écrit `α' = -α`.
- arXiv 2601.04628, éq. (38) et (39), donne `α` dans `[-1/3, 0]` avec
  `(1-α) K Σ1 + α K Σ0`, qui place le poids du mauvais côté. Sur l'oscillateur
  amorti, ce signe ramène les erreurs sur `u` et `v` à l'ordre 1.

**Écart entre sources : la force à l'intérieur d'un pas.** Le moteur pondère les
deux extrémités, comme Gavin, et non `F(t0 + (1+α) h)`, comme Negrut et al. Les
deux coïncident pour une force linéaire sur le pas, ce qui est le cas de tout le
corpus. Pour une impulsion nulle aux deux bouts, avec son sommet à `0,9 h`, le
moteur ne bouge pas (`test_which_load_is_taken_inside_a_step`).

## Résultats

37 cas, `corpus/hht/`, une barre `k = 400`, masse `m`, amortisseur `c`. Les 30 cas
calculés sont dans les tolérances (au pire 2e-5 de l'écart permis), les 7 refus
donnent le diagnostic attendu. Bornes et tolérances sont dans le commit
`c6445bd`, antérieur à toute exécution du moteur.

Schéma discret :

- `α = 0`, `NEWMARK_BETA 0.25` + `GAMMA 0.5` et l'absence de réglage donnent des
  sorties identiques.
- Libre, amorti, forcé (échelon, sinus), appui chargé : `u`, `v`, `a` et la
  réaction suivent les deux résolutions à 80 chiffres.
- Refusés : `α > 0` (même `1e-300`), `α < -1/3` (même d'un ulp), un mot, `α`
  avec `NEWMARK_BETA` ou `NEWMARK_GAMMA`. `-1/3` est accepté.

Comportement physique, par rapport à la solution continue :

- `u` et `v` sont d'ordre 2 en `h` pour `α = 0` et `-0,1`.
- **`a` et les réactions de `α < 0` se rapportent à `t1 + α h`, pas à `t1`.** `a`
  est d'ordre 2 à cet instant et tend vers l'ordre 1 à la date affichée.
- L'énergie libre est conservée pour `α = 0`. Sur les quatre cas libres du
  corpus, après 20 pas, la perte croît avec la valeur absolue de `α`.
- À `ω h = 1000`, le rayon spectral vaut environ `(1+α)/(1-α)` : 1 ; 0,818 ; 0,508.

## Limites

- **Masse très légère : avec `α < 0`, les réponses n'ont en général pas de
  limite finie.** Cas à une inconnue, `k = 400`, `F = 400` constante, `m → 0` à
  `α`, `c`, `h` et rang `n ≥ 1` fixés, `R0 = F - c v0 - k u0` non nul. Une
  réponse « diverge » quand le coefficient de `1/m` de son développement n'est
  pas nul. Ce coefficient peut s'annuler à certains rangs.

  Dérivation. Notons `U_n, V_n, A_n` les limites de `m u_n, m v_n, m a_n`. Les
  termes en `1/m` de l'équilibre donnent `c V_n + k U_n = 0` pour `n ≥ 1`. Avec
  les deux relations de Newmark, et `κ = c / (k h)`, `d = κ (1/2-α) + β` :

  - `V_0 = 0`, `A_0 = R0`, `V_1 = α² h R0 / (4 d)`,
    `A_1 = -R0 (κ (1/2+α) + 1/2 - β) / d` ;
  - `x_{n+1} = T x_n - P x_{n-1}` pour `x = V` ou `A`, avec
    `T = -(2 α κ + (1-α²)/2) / d` et `P = ((1+α)²/4 - κ (1/2+α)) / d`.

  | Réglage | `u_n` | `v_n` | `a_n` |
  | --- | --- | --- | --- |
  | `α = 0`, tout `c`, tout `n` | borné | borné | diverge, `(-1)^n R0/m` |
  | `α < 0`, `c = 0`, tout `n` | borné | diverge | diverge, sauf un `α` par rang `n ≥ 2` |
  | `α < 0`, `c > 0`, `n = 1` | diverge | diverge | diverge |
  | `α < 0`, `c > 0`, `n ≥ 2` | selon `α`, `c / (k h)`, `n` | comme `u_n` | selon `α`, `c / (k h)`, `n` |

  Au premier pas, avec `D = γ c + β h k` :
  `m u1 → -α² h² c R0 / (4 D)`, `m v1 → α² h² k R0 / (4 D)` et
  `m a1 → -R0 (c (1-γ) + k h (1/2-β)) / D`. Aucun des trois ne s'annule pour
  `α` dans `[-1/3, 0[` et `c > 0`.

  **Sans amortissement**, la récurrence a la racine double
  `λ = -(1+α)/(1-α)`, d'où :

  - `m v_n → n λ^(n-1) α² h R0 / (1-α)²`, jamais nul pour `α < 0` ;
  - `m a_n → λ^n (1 + 2 α n / (1-α²)) R0`, nul seulement si
    `α = n - √(n²+1)`, qui tombe dans `[-1/3, 0[` pour `n ≥ 2`. Pour
    `α = 2-√5`, `h = 0,25`, départ au repos, `a_2 → -199,623058987`.

  `u_n` reste borné. Au premier pas il tend, depuis le repos, vers
  `2 F / (k (1+α) (1-α)²)` (1,84 pour `α = -0,1`), alors que `v1` finit, pour
  `m` assez petit, par dépasser la borne `F / √(k m)` que donne l'énergie de la
  solution continue.

  **Avec amortissement**, rien ne se généralise au-delà du premier pas. Depuis
  le repos, à `α = -0,25` et `h = 0,25` sauf mention :

  - `c = 6,25` : `a_2 → -160,217687075`, borné, alors que `u_2` et `v_2`
    divergent ;
  - `c = 93,75` (`T = 0`) : `u_n` et `v_n` sont bornés à tous les rangs pairs,
    `a_2` diverge ;
  - `α = -1/3`, `c = 100`, `h = 0,375` (`T = P = 0`) : `u_n`, `v_n`, `a_n` sont
    bornés à tous les rangs `n ≥ 2`.

  Ces annulations demandent la valeur exacte de `α`. Les références de
  `test_light_mass_exceptions` calculent `2-√5` et `-1/3` à 80 chiffres. Avec le
  flottant le plus proche, un terme en `1/m` très petit subsiste.

  Pour `α = 0`, « borné » veut dire à `h` et `n` fixés, pas exact. **Ne pas
  confondre le schéma trapézoïdal sans masse et la solution continue.** La
  solution continue de `c u' + k u = F` part de `v(0) = (F - k u0)/c` et vaut
  depuis le repos `v(t) = (F/c) exp(-k t / c)`. La règle trapézoïdale, lancée de
  cette même vitesse, en est une approximation discrète. La limite de HHT à
  `α = 0` vérifie `c v_n + k u_n = F - (-1)^n R0` : avec amortissement, son `u_n`
  est celui de cette référence trapézoïdale, et son `v_n` s'en écarte de
  `-(-1)^n R0/c`. L'écart de 50 (`c = 8`, depuis le repos) se mesure donc contre
  la référence trapézoïdale, pas contre la solution continue :

  | `v_1`, `c = 8`, `h = 0,25` | valeur |
  | --- | --- |
  | limite du schéma HHT, `α = 0` | 13,7931 |
  | référence trapézoïdale sans masse | -36,2069 |
  | solution continue sans masse | 0,0001863 |

  Sans amortissement, `α = 0` depuis le repos donne `|v_n| → 4 n F / (k h)`, qui
  croît avec `n`. Si `R0 = 0`, il n'y a aucun terme en `1/m`. À l'équilibre,
  `u0 = F/k` et `v0 = 0`, rien ne bouge.

  Avec amortissement, `c = 8`, `m = 2^-40`, `α = -0,1` :

  | `h` | `u` au premier pas, schéma | solution continue sans masse |
  | --- | --- | --- |
  | 0,25 | -1,57e10 | 1,000 |
  | 0,025 | -7,03e8 | 0,713 |
  | 0,0025 | -1,08e7 | 0,118 |
  | 2,5e-5 | -1,14e3 | 0,00125 |

  `a0 = F/m` vaut 4e14 et, comme `γ ≠ 2β`, la vitesse en garde une part en
  `α² a0`, que l'amortissement reporte sur le déplacement. Choisir une autre
  accélération initiale serait un autre algorithme. Le moteur n'a été comparé
  au schéma sur ces cas qu'à `m = 2^-40`, `h = 0,25` (`hht_light_*`, dans les
  tolérances). Les limites, les autres pas et les autres masses sont des
  contrôles analytiques seuls (`test_light_mass_limits`,
  `test_light_mass_exceptions`, `test_light_mass_recurrence`,
  `test_trapezoidal_reference_is_not_the_continuous_solution`).
- **Hors dynamique, `HHT_ALPHA` est ignoré sans contrôle ni avertissement** :
  `5.` et `'ABC'` passent en statique.
- Non couverts : plusieurs inconnues libres, non-linéarités, contact, pas
  variables ou coupés, vitesses imposées. `DYNE` n'a pas de HHT.

## Rejouer

```sh
cargo build -p gibiane-cli
python3 -I corpus/hht/generate.py            # entrées et manifeste, sans moteur
python3 -B corpus/hht/run.py --engine-cmd target/debug/gibiane \
  --engine-parse-only-flag --parse-only --evidence-dir target/hht-evidence   # code 2 attendu
GIBIANE_ENGINE=target/debug/gibiane python3 -B corpus/hht/test_hht.py
python3 -B corpus/hht/collect.py target/hht-evidence/<run>
```

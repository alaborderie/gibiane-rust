# Rapport

`paper.html`, à la racine, s'ouvre sur la synthèse du rejeu unifié de `b825eee`
(26 corpus, 761 cas, 0 comparaison Cast3M), l'inventaire audité à `a5bf377` et les
bancs au protocole 1.2 du même binaire. Il garde ensuite dix campagnes historiques
non additionnées : W3 (`c072879`), W4 (`e95ebd8`), W5 (`f48db0d`),
scaling-analytical (`0d6f275`) et les mesures répétées au protocole 1.2
(`c8c3e3c`, temps et mémoire Rust seuls) et le changement de phase isotherme
(`3ed85a3`, portée analytique) et `DYNE` avec des masses de 2⁻⁴⁰ (avant/après, rejeu
sur `af09dce`, portée analytique), puis les couplages thermo-mécaniques, état historique au
commit `8bd002c` (45/48 cas, trois échecs, 48 comparaisons Cast3M bloquées), enfin le schéma HHT-α
linéaire à une inconnue (`bf3289b`, 37 entrées dont 7 refus) et à trois inconnues (`2404de5`, 31
entrées dont 4 refus), portée analytique. Cette partie présente
aussi l'inventaire de `f48db0d` et une liste partielle de notices publiques. Il ne
contient aucun résultat de performance comparatif. `build.py` le produit hors
ligne à partir des preuves versionnées dans le dépôt.
Bibliothèque standard de Python seule, testé avec Python 3.15.

```sh
python3 report/build.py                 # vérifie les preuves et écrit paper.html
python3 report/build.py --check         # échoue si les preuves ou la page diffèrent
python3 -m unittest discover report     # régénération, cohérence, données manquantes, liens
```

La page n'est pas à éditer à la main. La génération n'utilise ni le moteur, ni
le réseau, ni Git, ni un autre worktree.

## Preuves

| Chemin | Contenu |
| --- | --- |
| `evidence/final-b825eee/` | rejeu unifié : totaux, un tableau par corpus, journaux des contrôles, sorties brutes |
| `../benchmarks/evidence/final-b825eee-protocole-1.2/` | bancs 1.2 sur `v1` et `scaling-analytical`, même binaire |
| `evidence/inputs/inventory-final-a5bf377.json` | inventaire audité : 188 / 18 / 1 / 0 sur 207 |
| `evidence/merge-c072879.tar.xz` | les 984 fichiers originaux de la campagne, inchangés |
| `evidence/merge-c072879/` | copies lisibles de certains d'entre eux, comparées à l'archive |
| `evidence/inputs/` | les manifestes du corpus (cinq W3, un W4, un W5), les inventaires (`3cb7715`, historique, et `f48db0d`) et les notices (`f48db0d`) |
| `evidence/w5-f48db0d/` | rejeu W5 sur `f48db0d` : résultats, entrées, provenance, simulation du lanceur |
| `../corpus/scaling-analytical/evidence/first/` | premier relevé scaling (13 cas) : statuts et durées, aucune valeur calculée ; lu sur place |
| `evidence/phase-change-3ed85a3/` | rejeu des 12 cas phase-change sur `3ed85a3` : lanceur officiel (code 77), sorties brutes, tests, script `run.sh` |
| `../corpus/newmark-dyne/evidence/` et `original/` | `DYNE` : tableaux avant/après et les sept programmes de la revue ; lus sur place |
| `evidence/integration-af09dce/` | rejeu intégré sur `af09dce` (`DYNE` 18 cas, W4, W5, changement de phase), archive lue en mémoire |
| `../corpus/thermo-mechanical/evidence/results.json`, `../corpus/thermo-mechanical/manifest.json`, `../docs/thermo-mechanical-evidence.md` | état historique au commit `8bd002c` ; lus sur place, immuables |
| `../corpus/hht/` et `../corpus/hht-coupled/` (manifestes, entrées, relevés, `closed_forms.py`), `../docs/hht.md`, `../docs/hht-coupled.md` | HHT-α ; lus sur place, immuables |
| `evidence/inputs/inventory-hht.json` | inventaire après le contrôle HHT : seul `dynamics.HHT` y diffère du précédent |
| `evidence/scaling-0d6f275-raw.tar.xz` | dossier brut du même relevé (105 fichiers, dont les 202 valeurs), archivé après coup |
| `../benchmarks/evidence/scaling-analytical-protocole-1.2/` | campagne 1.2 : séries brutes, journaux, rapport et valeurs des champs ; lus sur place |
| `../corpus/wave5-quadratic/evidence/` | trois exécutions W5 antérieures (`e940995`), lues sur place, non additionnées |
| `../corpus/wave4-fields/evidence/rerun/` | exécution W4 approuvée, lue sur place |
| `../corpus/wave4-fields/evidence/` (hors `rerun/`) | première exécution W4, gardée comme contrôle, non comptée |

Pour l'état final, le générateur épingle le `SHA256SUMS` des deux dossiers, vérifie chaque
fichier, recompte les totaux depuis les tableaux par cas et les journaux, recalcule les
statistiques des bancs et confronte l'inventaire aux 207 identifiants de référence. Il
n'ouvre pas `raw.tar.xz`, dont il ne vérifie que l'empreinte. Trois points de la
progression (105, 132, 136) viennent de l'historique Git : un test les recontrôle, pas la
génération.

Pour W3, le générateur épingle l'empreinte de `SHA256SUMS`, vérifie chaque fichier de
l'archive et chaque manifeste contre les `summary.json`, et s'arrête sur un cas,
une répétition ou une grandeur manquante. L'archive ne contient ni binaire ni
donnée Cast3M. Ses journaux citent des chemins absolus du poste de mesure. La
génération n'ouvre pas ces chemins, mais elle exige l'archive elle-même.

Les preuves W4 n'ont pas de `SHA256SUMS` : `W4_SHA` épingle tout le dossier.
Le générateur recalcule les 210 écarts et les 12 sensibilités, puis les compare
aux journaux `fields-engine.log`.

`BENCH_SHA` épingle tout le dossier de la campagne 1.2. Le générateur importe
`../benchmarks/` et `../harness/` pour relire les journaux, rejuger les 840
valeurs et recalculer `RAPPORT.md`. La comparaison des outils avec le commit
mesuré demande Git : elle reste dans `benchmarks/campaign.py rapport` et dans les
tests, pas dans la génération.

`W5_SHA` épingle tout le rejeu W5 ; chaque exécution antérieure et chaque
instantané `f48db0d` a sa propre empreinte. Le générateur relit les 32 valeurs et
le refus dans les sorties brutes, puis les compare au manifeste W5.

`PHASE_SHA` épingle tout le rejeu phase-change. Le générateur recalcule les
formules, relit les valeurs dans les sorties brutes, rejuge les cinq refus et
calcule l'ordre observé de Stefan. L'inventaire après rejeu est un instantané
distinct (`inputs/inventory-phase-change.json`) : seul `thermal.phase-change` y
diffère de celui de `f48db0d`.

Pour `DYNE`, le générateur épingle les deux dossiers du corpus, l'instantané
`inputs/newmark-dyne-manifest.json` et le dossier d'intégration. Il vérifie chaque
membre de l'archive contre son `SHA256SUMS`, refuse un membre qui n'est pas un
fichier au chemin relatif, et n'extrait ni n'exécute rien. Il recalcule les
références par `harness/analytical.py`. Pour W4, W5 et le changement de phase sur
`af09dce`, il relit les verdicts sans rejuger les valeurs.

Pour le thermo-mécanique, le générateur épingle les trois fichiers et lit le JSON en mode
strict (ni `NaN`, ni `Infinity`, ni clé répétée). Il recompose les 48 verdicts, les 330/333
valeurs et les sept séries de raffinement sans rien exécuter. Les instants d'arrêt plastique
ne sont pas dans `results.json` : la page les recalcule avec les dix découpages au plus du
moteur de `8bd002c`. Un état plus récent demande une nouvelle section, pas la réécriture de
ces preuves.

Pour HHT-α, `HHT_SHA` épingle en une empreinte les fichiers ci-dessus. Le générateur rejuge les
valeurs à une inconnue, relit les verdicts à trois inconnues (leurs valeurs brutes ne sont pas
archivées) et calcule les ordres, les limites à masse faible et l'effet d'une sortie hors grille avec
les deux `closed_forms.py` épinglés, exécutés depuis les octets vérifiés. Le tableau d'ordres
jusqu'à 8192 paires de pas est relu dans la note et n'est pas recalculé.

L'archive scaling vient du dossier `target/scaling-analytical/run-*/` laissé par
`corpus/scaling-analytical/run.sh`, non suivi par Git. Aucune empreinte de ses
valeurs n'existait au moment de l'exécution : le générateur le recoupe avec la
preuve versionnée (versions, horodatage, manifeste, entrées, durées) puis épingle
son empreinte (`SCALING_RAW_SHA`). Elle a été produite par
`build.pack(build.read_tree(DOSSIER))`.

`build.py ingest DOSSIER` a créé l'archive. Pour la refaire hors ligne à partir
de la campagne archivée, depuis la racine du dépôt :

```sh
campagne=$(mktemp -d)
tar -xJf report/evidence/merge-c072879.tar.xz -C "$campagne"
python3 report/build.py ingest "$campagne"
```

La commande lit les manifestes historiques de `evidence/inputs/` et les preuves
W4 versionnées. Elle ne lit jamais les manifestes actuels du corpus, qui ont pu
changer depuis l'exécution (c'est le cas de `negative-cases`). Elle vérifie tout
ce que la page demande, W5 compris, avant d'écrire : un instantané absent ou modifié, une
preuve W4, W5 ou scaling modifiée ou une campagne différente la font échouer sans rien écrire.
Restaurer alors le fichier depuis le dépôt.

Pour une autre campagne, mettre à jour les constantes en tête de `build.py`,
placer les manifestes et l'inventaire utilisés par cette campagne dans
`evidence/inputs/`, puis relire les textes fixes de la page (limites, constats
de revue).

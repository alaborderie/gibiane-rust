# Protocole de mesures répétées, version 1.2

Outil : `benchmarks/campaign.py`. Il importe `harness/compare.py` sans le
modifier. Toute modification des règles ci-dessous change le numéro de version
(ici et dans `PROTOCOL_VERSION`). Chaque campagne enregistre la version et le
SHA256 de ce fichier.

La version 1.1 ajoute la vérification des preuves et trois refus de ratio. Le
pilote `evidence/pilote-v1` suit la version 1.0, lisible au commit `9e67aa5` ;
ses fichiers sont inchangés.

La version 1.2 exige au moins un échauffement, à la saisie comme à la
vérification, et refuse les champs d'exécution sur un côté non exécuté. Une
campagne 1.1 saine garde son rapport, sans ratio.

## Audit des frontières de mesure existantes

| Point | Moteur (`compare.measure`) | Oracle (`run_cast3m_oracle.sh`) |
| --- | --- | --- |
| Temps | `perf_counter` autour de GNU time, du moteur et de la lecture des tubes | `monotonic` autour de `Popen` du lanceur et `wait4`, arrondi à 1 ms |
| Mémoire | `%M` de GNU time | `ru_maxrss` d'un enfant direct de Python |
| Sorties | tubes | fichiers |
| Environnement | hérité | `HOME` et `TMPDIR` privés, sans affichage |

Les valeurs `wall_time_s` et `peak_rss_kib` de ces deux chemins ne sont pas
comparables. Sous Linux, un enfant hérite du pic mémoire de son parent à
travers `exec` : le runner ne peut pas rapporter moins que l'empreinte de son
Python. Vérification faite sur `/bin/true`, hors Cast3M : 18776 KiB par le
runner (`--launcher /bin/true`), 1476 KiB par GNU time.

## Frontière commune

Cast3M et Rust sont mesurés par le même appel, `compare.run_engine` :

- copie du même `.dgibi` (SHA256 du manifeste) dans un dossier temporaire neuf ;
- commande `/usr/bin/time -f %M <programme> <copie>`, mêmes tubes, même
  environnement hérité ; pour Cast3M le programme est le lanceur vérifié par le
  runner ;
- temps mural en secondes : création du processus, exécution, vidage des tubes,
  fin. La copie, le calcul d'empreinte et l'analyse des sorties sont exclus ;
- mémoire en KiB (1024 octets) : pic résident du **plus gros** processus parmi
  le programme et ses descendants attendus. Ce n'est pas leur somme. Un
  descendant détaché et non attendu n'est pas compté ; un descendant qui garde
  un tube ouvert allonge le temps mural.

Le temps et la mémoire propres au runner ne servent jamais à un ratio. Il ne
donne que le verdict de l'oracle. Un témoin vide (`true` par la même sonde) est
mesuré à chaque échantillon et publié brut, sans soustraction.

## Déroulement

1. Au moins 5 répétitions mesurées par cas, précédées d'au moins 1 échauffement
   (1 par défaut) marqué `echauffement`, conservé et exclu des statistiques.
2. Les répétitions bouclent sur les cas : répétition 1 de tous les cas, puis 2.
3. À chaque échantillon : témoin vide, **vérification oracle**, puis les deux
   mesures. L'ordre Cast3M/Rust alterne d'une répétition à l'autre.
4. Aucune répétition n'est rejouée ni écartée.

Statuts par côté : `OK` (exécution propre et références analytiques tenues),
`ECHEC`, `BLOQUE` (oracle non vérifié ; code 77 du runner), `NON_TESTE` (prévu
mais non exécuté : entrée modifiée, moteur absent, interruption). Tous restent
dans les dénombrements. Un oracle absent n'est jamais compté comme réussite, et
Cast3M n'est alors pas mesuré.

## Refus de ratio

Le ratio Rust/Cast3M (médiane sur médiane) est `REFUSÉ`, avec ses causes, dès
que l'une est vraie :

- données synthétiques, ou autre sonde ;
- moins de 5 répétitions mesurées ;
- un échantillon non `OK` d'un côté, échauffements compris ;
- résultats Rust et Cast3M hors tolérance du manifeste entre eux ;
- témoin vide incomplet, mesure absente, ou médiane d'un côté sous 2 fois
  (temps) ou 1,2 fois (mémoire) celle du témoin vide ;
- pour le temps : charge à 1 min supérieure au nombre de cœurs logiques ;
- protocole antérieur à celui de l'outil ;
- arbre git modifié au départ : les empreintes des outils ne peuvent pas être
  confrontées au commit ;
- cas sans référence.

Les seuils sont des choix de ce protocole, pas des résultats.

## Vérification des preuves

Elle précède tout rapport (`benchmarks/integrity.py`), en fin de campagne comme
avec `rapport`. Au premier défaut, l'outil liste les causes sur la sortie
d'erreur, sort avec le code 3, et n'écrit ni rapport, ni statistique, ni ratio.
Ce refus est distinct du ratio `REFUSÉ`, qui concerne des preuves saines.

- **Forme** : tout champ utilisé existe et a le bon type ; durées et mémoires
  sont des nombres finis strictement positifs ; `NaN` et `Infinity` sont
  rejetés. Un côté non exécuté (`NON_TESTE`, `BLOQUE`, Cast3M sans oracle
  vérifié) ne porte que `statut` et `raison`.
- **Plan** : chaque cas a exactement ses échauffements (au moins 1) et
  répétitions, une fois
  et dans l'ordre. Une campagne interrompue n'a donc pas de rapport.
- **Statuts** : un oracle `OK` exige le code 0, un manifeste oracle `VERIFIED`,
  le même lanceur, la même version et ses références tenues ; sans lui, Cast3M
  ne peut pas porter de mesure. Un côté `OK` tient ses références.
- **Séries** : ordre alterné respecté, et chaque mesure commence après la fin de
  la précédente (tolérance : 1 ms plus 0,1 % de la durée).
- **Journaux** : archive présente et d'empreinte enregistrée, un dossier par
  échantillon, sorties conformes à leur SHA256. Métriques, mémoire et verdict du
  runner sont relus dans les journaux et comparés à `campaign.json`, qui doit
  aussi être identique à sa copie archivée.
- **Origine** : cas et tolérances identiques au manifeste du corpus ; si l'arbre
  était propre, empreintes des outils identiques aux fichiers du commit.

Les journaux 1.0 ne contiennent pas les temps. Seul le pilote publié, reconnu
par le SHA256 de ses deux fichiers, est donc accepté dans cette version.

## Conservation

Le dossier de sortie, neuf ou vide, reçoit `campaign.json` (séries brutes,
versions, empreintes, environnement, charge ; réécrit après chaque
échantillon), `RAPPORT.md`, `journaux/` et `journaux.tar.xz` (sorties de chaque
exécution, copies de `campaign.json` et du manifeste). Les empreintes des
sorties et de l'archive figurent dans `campaign.json`. `rapport --out` crée un
fichier neuf et ne remplace jamais un fichier existant ; une redirection du
shell vers un ancien rapport l'effacerait avant toute vérification.

## Reproduction

```sh
CARGO_INCREMENTAL=0 cargo build --release --locked -j 1
python3 benchmarks/campaign.py mesurer --out <dossier vide>
python3 benchmarks/campaign.py rapport <dossier>/campaign.json --out <neuf>
python3 -m unittest discover benchmarks
```

Sortie : 0 tout `OK`, 1 au moins un `ECHEC`, 2 sinon s'il reste du `BLOQUE` ou
du `NON_TESTE`, 3 preuves refusées. Le moteur n'est pas construit par la campagne : le commit et
l'état de l'arbre enregistrés décrivent le dépôt, et l'identité du binaire est
son SHA256.

## Limites

- Les empreintes ne sont pas signées. Une falsification qui réécrit ensemble
  journaux, copie et empreintes n'est pas détectable, en particulier sur les
  temps, qui n'ont pas de second relevé.
- La branche « oracle vérifié » n'est testée qu'avec un lanceur simulé, isolé
  dans un dossier temporaire et marqué synthétique : ce n'est pas une preuve de
  compatibilité Cast3M.
- Le chemin « Cast3M mesuré » n'a jamais tourné avec un vrai Cast3M. Le fait
  que son lanceur accepte un chemin absolu et l'environnement hérité reste à
  vérifier à la première installation.
- Machine partagée, ni fréquence ni affinité fixées.
- La vérification oracle précède les deux mesures : avec Cast3M installé, son
  cache disque serait chaud.
- Temps CPU, entrées/sorties et mémoire cumulée ne sont pas mesurés.
- Le corpus v1 est minuscule : ces cas mesurent surtout le démarrage.

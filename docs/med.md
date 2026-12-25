# Fichiers MED

`SORT 'MED'` écrit et `LIRE 'MED'` relit de vrais fichiers MED (HDF5), avec le
binaire `gibiane-med`. **Aucune comparaison avec Cast3M : l'oracle est `BLOQUÉ`**
(`docs/oracle-status.md`). Les contrôles portent sur l'interopérabilité seule.

## Construire

Le binaire `gibiane` reste sans dépendance et se compile hors ligne. Il refuse
`MED` avec un message qui renvoie ici. Il n'écrit plus de résumé `.medtxt` :
`SORT 'GIBI'` donne le même listing texte.

`gibiane-med` a son propre espace de travail, `interop/med`, et demande :

- la bibliothèque HDF5 et ses en-têtes (essayé avec 2.3.0) ;
- le paquet Rust `hdf5-metno` 0.15.5, fixé par `interop/med/Cargo.lock`.

```bash
cd interop/med
cargo fetch --locked                       # une fois, avec réseau
HDF5_DIR=/chemin/hdf5 cargo build --release --offline --locked
target/release/gibiane-med programme.dgibi
```

`HDF5_DIR` est le préfixe qui contient `include` et `lib`. Il est inutile si
HDF5 est installé dans les dossiers du système.

Une dépendance facultative dans l'espace principal ne convenait pas : Cargo
réclame alors `hdf5-metno` même quand elle est inactive, et la compilation hors
ligne échoue sur une machine neuve.

## Syntaxe

```
OPTI 'SORT' 'fichier.med' ;
SORT 'MED' maillage (chpoint ('nom')) (mchaml ('nom')) ... ;
TAB1 = LIRE 'MED' 'fichier.med' ;
```

`TAB1` contient le maillage, chaque groupe (en `MAILLAGE`) et chaque champ
(`CHPOINT` ou `MCHAML`), indexés par leur nom dans le fichier.

Un nœud du fichier qu'aucun élément n'utilise est gardé dans le maillage sous
forme d'un `POI1`, pour que `NBNO` compte tous les nœuds. `NBEL` compte aussi ces
points. `SORT 'MED'` les réécrit comme des nœuds seuls, sans élément `PO1`. Ils le
restent quand on les sélectionne ou les transforme (`ELEM`, `ET`, `DIFF`, `POIN`
sur un maillage, `CHAN`) et après `SAUV` et `REST`. Un point tiré d'un `CHPOINT`
ou construit par `MANU` est un `POI1` ordinaire, écrit comme élément `PO1`.

Origine de cette syntaxe : extraits de la notice `SORT`, de la notice `LIRE` et
de « Starting with Cast3M » rendus par un moteur de recherche le 24 décembre
2026, et `corpus/third-party-candidates/failurecriteria/ct20_2d.dgibi` pour
l'accès aux groupes (`ME.ST`). Les pages du CEA n'ont pas été ouvertes. Le nom
facultatif après chaque champ est la forme que ce moteur accepte déjà pour `VTK`.
Le nom `MAILLAGE` donné au maillage écrit est un choix d'ici.

## Correspondance

| Gibiane | MED |
| --- | --- |
| `POI1 SEG2 SEG3 TRI3 TRI6 QUA4 QUA8` | `PO1 SE2 SE3 TR3 TR6 QU4 QU8` |
| `TET4 PYR5 PRI6 CUB8 TE10 CU20` | `TE4 PY5 PE6 HE8 T10 H20` |
| `CHPOINT` | champ `NOE`, avec un profil s'il ne couvre pas tous les nœuds |
| `MCHAML` constant ou au centre | champ `MAI.<type>`, une valeur par élément |
| `MCHAML` aux nœuds des éléments | champ `NOE.<type>` |

- MED tourne la base des solides dans l'autre sens et place les sommets avant les
  milieux. Les nœuds et les valeurs aux nœuds sont réordonnés dans les deux sens.
- Le fichier suit MED 3.0, entiers sur 32 bits. La lecture accepte MED 3 et 4,
  entiers sur 32 ou 64 bits.
- Dans `CO`, les valeurs vont composante par composante, puis élément par élément,
  puis point par point.

Origine de la structure :

- [documentation MED 4.2](https://docs.salome-platform.org/med-4.2.0-documentation/index.html),
  textes, figures et tableaux « Connectivités de référence » ;
- `h5py` sur des fichiers écrits par code_aster, SALOME et MEDCoupling
  (`corpus/med/third-party`) ;
- le lecteur MED de `meshio` 5.3.5, sous licence MIT.

L'ordre des points vient d'un résultat code_aster de 54 `HEXA8` à 8 points :
la dispersion des contraintes dans un élément vaut 0,14 à 0,42 fois la dispersion
totale avec cet ordre, 0,83 à 0,99 avec l'ordre inverse.

## Ce qui est refusé

Un refus n'écrit rien. Un fichier qui existe déjà n'est jamais remplacé.

À l'écriture :

- valeurs aux points de Gauss, courbes, mots sans effet comme `TEMPS` ;
- `CHPOINT` dont les composantes n'ont pas les mêmes nœuds ;
- `MCHAML` qui ne couvre qu'une partie des éléments d'un type ;
- valeurs hors du maillage écrit, nœud hors de `OPTI DIME` ;
- nom de plus de 64 caractères (16 pour une composante), non ASCII ou avec `/`,
  ou employé deux fois ; `TABLE` et second `MAILLAGE`.

À la lecture :

- plusieurs maillages, plusieurs pas de calcul, maillage structuré ;
- éléments sans équivalent ici (`P15`, `P13`, `QU9`, polygones...) ;
- points de Gauss, profil sur des éléments, valeurs qui ne sont pas des réels
  doubles, composante sans nom sauf si elle est seule ;
- dimension différente de `OPTI DIME` ;
- deux objets du même nom, par exemple un groupe de nœuds et un groupe d'éléments
  `Top`, ce que SALOME permet ;
- tout contenu HDF5 que le lecteur ne connaît pas.

## Ce qui est perdu, avec un avertissement

- À l'écriture : couleurs, nature et titre des `CHPOINT`, sous-type des `MCHAML`,
  distinction entre valeur au centre et valeur constante.
- À la lecture : unités, instant du champ, noms et numéros facultatifs.

Un `CHPOINT` relu est de nature `INDETERMINE`.

## Contrôles

`corpus/med/README.md` décrit le corpus et sa vérification par `meshio` et `h5py`.
La bibliothèque MED elle-même n'a pas relu les fichiers écrits ici, ni SALOME, ni
Cast3M. La numérotation Gibiane de `TE10` et `CU20` garde la réserve de
`docs/quadratic-solids.md`.

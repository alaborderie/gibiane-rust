# Corpus MED

Contrôle d'interopérabilité de `SORT 'MED'` et `LIRE 'MED'`. Aucune valeur ne
vient de Cast3M : le lanceur officiel passe en premier sur chaque `.dgibi` et rend
77 `BLOQUÉ`.

- `med_*.dgibi` : 6 programmes qui écrivent un fichier MED. Les 13 types
  d'éléments, champs aux nœuds, par élément, aux nœuds des éléments et sur une
  partie des nœuds. `med_relire` relit aussi son fichier.
- `neg_med_*.dgibi` : 10 refus. Le message et les fichiers présents sont vérifiés.
- `manifest.json` : empreintes des entrées et valeurs attendues, posées à la main
  (coordonnées, nombre et mesure des éléments, coefficients des champs linéaires).
- `third-party/` : fichiers d'autres logiciels, lus par `interop/med/tests/med.rs`.
- `evidence/results.json` : dernier relevé.

```bash
uv venv venv --python 3.14
uv pip install --python venv/bin/python --only-binary :all: --require-hashes \
  -r corpus/med/requirements.txt
venv/bin/python -I corpus/med/check.py interop/med/target/debug/gibiane-med SORTIE
```

Code de sortie : 0 succès, 1 échec, 2 si tout passe mais que l'oracle est bloqué.

`meshio` 5.3.5 range mal les valeurs aux nœuds de plusieurs éléments et s'arrête
sur un champ absent d'un type d'élément. `check.py` lit ces valeurs avec `h5py`.

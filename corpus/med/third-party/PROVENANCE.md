# Fichiers MED tiers

Données de test, copiées sans changement. Aucun code n'est repris.

| Fichier | Écrit par | Dépôt et chemin | SHA-256 |
| --- | --- | --- | --- |
| `box.med` | code_aster 13.6, MED 3.3.1 | `nschloe/meshio` à `b2ee99842e11`, `tests/meshes/med/` | `2cf5acf2b5a22a10d1e169ab656d7830d165d5efd2f8f4e27f287d4349188888` |
| `cylinder.med` | SALOME 9.2.2, version ramenée à 3.0.0 par meshio | `nschloe/meshio` à `b2ee99842e11`, `tests/meshes/med/` | `69557124595d36444852b9995218c81c030516162bec4f25afd1d638c0a69f8f` |
| `elno_medcoupling.med` | MEDCoupling 9.15.0, MED 4.2.0 | `loumalouomega/meshioplusplus` à `43730314c736`, `tests/python/meshes/med/` | `f8be224f90621303941c27eaff79da10dde441cf2fe2347c7fd71130b03edd59` |
| `gauss_medcoupling.med` | MEDCoupling 9.15.0, MED 4.2.0 | `loumalouomega/meshioplusplus` à `43730314c736`, `tests/python/meshes/med/` | `5ed14348c954223a8a9b0a8d15cc2eb50947f812e61689367485767bff4e9a1f` |

Les deux dépôts sont sous licence MIT. Leurs `README.md` décrivent la production
de chaque fichier. Téléchargés le 24 décembre 2026.

Non copié, trop gros (4,8 Mo) : `input_code_aster.med` du second dépôt, SHA-256
`7d6baf3729690ce7194be1dbf9b7c014529006a364dd1a77eabb18ffb89008d9`. Il a servi à
établir l'ordre des points et la forme des profils (`docs/med.md`).

## Licence de meshio, `LICENSE.txt` à `b2ee99842e11` (`box.med`, `cylinder.med`)

```text
The MIT License (MIT)

Copyright (c) 2015-2021 Nico Schlömer et al.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

## Licence de meshioplusplus, `LICENSE` à `43730314c736` (`elno_medcoupling.med`, `gauss_medcoupling.med`)

```text
The MIT License (MIT)

Copyright (c) 2015-2021 Nico Schlömer et al.
Copyright (c) 2026 Vicente Mataix Ferrándiz

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

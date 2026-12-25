#!/usr/bin/env python3
"""Render only the status counts declared in the versioned project inventory."""
import collections
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
rust = (ROOT / 'Cargo.toml').exists()
file = 'inventory/coverage-v1.json' if rust else 'inventory/gibiane_coverage.json'
data = json.loads((ROOT / file).read_text())
items = data['items'] if rust else [i for d in data['domains'] for i in d['items']]
counts = collections.Counter(i['status'] for i in items)
labels = {'verified_oracle': 'Comparés à Cast3M', 'verified_analytical': 'Vérifiés analytiquement',
          'implemented_unverified': 'Implémentés sans validation', 'not_implemented': 'Non implémentés',
          'blocked_oracle': 'Comparaison bloquée', 'failed': 'En échec', 'excluded': 'Exclus'} if rust else {
          'passed': 'Comparés à Cast3M', 'blocked': 'Comparaison bloquée',
          'untested': 'Non testés', 'failed': 'En échec', 'excluded': 'Exclus'}
if set(counts) - labels.keys() or len(items) < (207 if rust else 373):
    sys.exit('Unknown coverage status or incomplete inventory')
source = (ROOT / 'SOURCE_REVISION').read_text().strip()
rows = ['# Couverture de Gibiane ' + ('Rust' if rust else 'Blood'), '',
        f'Révision source `{source}`. [Inventaire]({file}) · [Détail par domaine](inventory/COVERAGE.md)', '',
        '| Statut | Nombre |', '|---|---:|']
rows.extend(f'| {label} | {counts[key]} |' for key, label in labels.items())
rows += [f'| **Total** | **{len(items)}** |', '',
         'Le tableau reprend les statuts déclarés dans l’inventaire lors de la publication. '
         'Chaque projet a son propre périmètre. Les tests de compilation et les 14 mesures '
         'analytiques sur Linux et macOS ne donnent aucun crédit de comparaison avec Cast3M.',
         '', 'Les rapports HTML historiques conservent leurs dates et périmètres d’origine.', '']
page = '\n'.join(rows)
dst = ROOT / 'COUVERTURE.md'
if sys.argv[1:] == ['--write']:
    dst.write_text(page)
elif dst.read_text() != page:
    sys.exit('Run python3 scripts/coverage_report.py --write')

#!/usr/bin/env python3
"""The official oracle first on each file, then the engine. One line per run.

usage: replay.py ENGINE"""
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ORACLE = HERE.parent.parent / "scripts" / "run_cast3m_oracle.sh"
EXPECTED = {"thermal_same_bloq": "t_p1 = 100, t_pm = 50", "thermal_other_bloq": "t_p1 = 100, t_pm = 50, ou un refus",
            "mechanical_other_bloq": "u_pasapas = 1E-3, ou un refus"}

print("cas", "sha256", "attendu", "programme", "code", "resultat", sep="\t")
for name, expected in EXPECTED.items():
    path = HERE / f"{name}.dgibi"
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    with tempfile.TemporaryDirectory() as tmp:
        oracle = subprocess.run([ORACLE, path, f"{tmp}/out"], capture_output=True, text=True)
    print(name, digest, expected, "oracle", oracle.returncode, json.loads(oracle.stdout)["status"], sep="\t")
    run = subprocess.run([sys.argv[1], path], capture_output=True, text=True)
    lines = [x.strip() for x in run.stdout.splitlines() if not x.startswith(" $")]
    print(name, digest, expected, "gibiane", run.returncode, " | ".join(lines), sep="\t")

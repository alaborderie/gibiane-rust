#!/usr/bin/env python3
"""Replays the programs of the review, byte for byte: the official oracle first
on each file, then the engines given. Prints one line per run.

usage: replay.py NAME=ENGINE..."""
import hashlib
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ORACLE = HERE.parent.parent / "scripts" / "run_cast3m_oracle.sh"
NAMES = ["first", "simple", "simple-c", "cancel", "cancel-c", "free-overshoot", "free-damp-lost"]
NUMBERS = ["decimal-three", "decimal-one", "mixed-split", "mixed-cross", "mixed-near"]


def main():
    engines = [a.split("=", 1) for a in sys.argv[1:]]
    print("programme", "sha256", "moteur", "code", "resultat", sep="\t")
    for name in NAMES + NUMBERS:
        folder = HERE / "numbers" if name in NUMBERS else HERE
        path = folder / "original" / f"{name}.dgibi"
        digest = hashlib.sha256(path.read_bytes()).hexdigest()[:16]
        with tempfile.TemporaryDirectory() as tmp:
            oracle = subprocess.run([ORACLE, path, f"{tmp}/out"], capture_output=True, text=True)
        verdict = "BLOQUE" if oracle.returncode == 77 else oracle.stdout.strip()
        print(name, digest, "oracle", oracle.returncode, verdict, sep="\t")
        for label, engine in engines:
            run = subprocess.run([engine, path], capture_output=True, text=True)
            lines = [x.strip() for x in run.stdout.splitlines() if not x.startswith(" $")]
            print(name, digest, label, run.returncode, " | ".join(lines), sep="\t")


main()

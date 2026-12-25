#!/usr/bin/env python3
"""`harness/compare.py` on this corpus, unchanged, with the HHT verifier
registered for the run. Same arguments and exit codes: the official oracle runs
first on each file."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent.parent / "harness")]

from analytical import REFERENCES  # noqa: E402
from closed_forms import references  # noqa: E402
from compare import main  # noqa: E402

REFERENCES["hht_steps"] = references
sys.exit(main(["--manifest", str(HERE / "manifest.json"), *sys.argv[1:]]))

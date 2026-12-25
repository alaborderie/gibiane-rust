#!/usr/bin/env python3
"""`harness/compare.py` on this corpus, unchanged, with the closed form of the
two-zone bar registered for the run. Same arguments and exit codes."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent.parent / "harness")]

from analytical import REFERENCES  # noqa: E402
from closed_forms import references  # noqa: E402
from compare import main  # noqa: E402

REFERENCES["phase_multizone"] = references
sys.exit(main(["--manifest", str(HERE / "manifest.json"), *sys.argv[1:]]))

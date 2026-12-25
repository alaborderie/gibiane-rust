#!/usr/bin/env python3
"""Runs the two external Cast3M 2026 decks on DECONV, unmodified, as black boxes.

Usage: corpus/deconv/blackbox.py BINARY DGIBI_DIRECTORY [--write]
The decks belong to the CEA: they are read where they are, copied to a temporary
directory without network (bubblewrap), and erased. Nothing of their text is kept,
only hashes, exit codes and the numbers their own check compares.
Exit: 0 both decks end without an error, 1 otherwise.
"""
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ORACLE = HERE.parents[1] / "scripts/run_cast3m_oracle.sh"
DECKS = {
    "test_deconv1.dgibi": "12e617c82ec2cbb30a8160a8fe0bc2bd8492277e941d96fc2547ce4f563ee76c",
    "test_deconv2.dgibi": "6ac0e61e79fea397713b38b1291a6c1bc59d1d9f422df798f58f05340ff8e2ed",
}


def main():
    binary, folder = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
    results = []
    for name, digest in DECKS.items():
        source = (folder / name).read_bytes()
        if hashlib.sha256(source).hexdigest() != digest:
            sys.exit(f"{name}: not the deck that was studied")
        with tempfile.TemporaryDirectory(prefix="deconv-") as temp:
            work = Path(temp) / "work"
            work.mkdir()
            (work / name).write_bytes(source)
            oracle = subprocess.run([str(ORACLE), str(work / name), str(Path(temp) / "oracle")],
                                    capture_output=True).returncode
            box = ["bwrap", "--ro-bind", "/", "/", "--dev", "/dev", "--proc", "/proc", "--unshare-net",
                   "--bind", str(work), str(work), "--chdir", str(work), str(binary)]
            parsed = subprocess.run(box + ["--parse-only", name], capture_output=True, timeout=60).returncode
            run = subprocess.run(box + ["--json-summary", name], capture_output=True, text=True,
                                 errors="replace", timeout=60)
            left = sorted(p.name for p in work.iterdir() if p.name != name)
        summary = json.loads(next(l for l in reversed(run.stdout.splitlines()) if l.startswith('{"status"')))
        numbers = {k: summary["scalars"].get(k) for k in ("VAL1", "VAL2", "ERR1")}
        results.append({"deck": name, "sha256": digest, "stage2_parse_exit": parsed,
                        "stage3_exit": run.returncode, "stage3_reached_fin": summary["finished"],
                        "stage4_script_error": summary["error"], "stage4_compared": numbers,
                        "stage5_oracle_exit": oracle, "stage5": "BLOCKED" if oracle == 77 else "UNCHECKED",
                        "warnings": summary["warnings"], "files_written": left})
        print(name, "parse", parsed, "run", run.returncode, "fin", summary["finished"], numbers, "oracle", oracle)
    if "--write" in sys.argv:
        record = {"binary_sha256": hashlib.sha256(binary.read_bytes()).hexdigest(), "network": "none",
                  "scope": "exit status and self-check of each deck; no Cast3M run", "decks": results}
        (HERE / "evidence/blackbox.json").write_text(json.dumps(record, indent=2) + "\n")
    sys.exit(any(r["stage2_parse_exit"] or r["stage3_exit"] or not r["stage3_reached_fin"] for r in results))


if __name__ == "__main__":
    main()

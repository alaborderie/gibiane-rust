#!/usr/bin/env python3
"""Publish corpus/v1 atomically and read-only; verify it if already there.

Never overwrites an existing publication.
"""
import json
import os
import shutil
import sys
from pathlib import Path

from compare import REPO, sha256

DEFAULT_DEST = Path.home() / ".local/share/gibiane-benchmark/corpus-v1"


def verify(directory):
    """Return a list of problems; empty means manifest and files agree."""
    try:
        manifest = json.loads((directory / "manifest.json").read_text())
        cases = manifest["cases"]
        problems = []
        for case in cases:
            path = directory / case["path"]
            if not path.is_file():
                problems.append(f"missing {case['path']}")
            elif sha256(path) != case["sha256"]:
                problems.append(f"SHA256 mismatch: {case['path']}")
        expected = {c["path"] for c in cases} | {"manifest.json"}
        extra = sorted(p.name for p in directory.iterdir()
                       if p.name not in expected)
        problems += [f"unexpected file: {name}" for name in extra]
    except (OSError, ValueError, KeyError, TypeError) as exc:
        return [f"unreadable publication: {exc!r}"]
    return problems


def publish(source, dest):
    """Return ('published'|'exists', problems)."""
    if os.path.lexists(dest):
        return "exists", verify(dest)
    problems = verify(source)
    if problems:
        raise ValueError(f"source corpus invalid: {problems}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    staging = dest.parent / f".{dest.name}.staging.{os.getpid()}"
    staging.mkdir()
    try:
        for item in source.iterdir():
            shutil.copyfile(item, staging / item.name)
        problems = verify(staging)
        if problems:
            raise ValueError(f"staged copy invalid: {problems}")
        for item in staging.iterdir():
            item.chmod(0o444)
        staging.chmod(0o555)
        try:
            # Fails on a non-empty dest, so a concurrent publisher wins.
            os.rename(staging, dest)
        except OSError:
            if not os.path.lexists(dest):
                raise
            return "exists", verify(dest)
    finally:
        if staging.exists():
            staging.chmod(0o755)
            shutil.rmtree(staging)
    return "published", verify(dest)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    dest = Path(argv[0]) if argv else DEFAULT_DEST
    source = REPO / "corpus" / "v1"
    state, problems = publish(source, dest)
    print(f"{state}: {dest}")
    for path in sorted(dest.iterdir()):
        print(f"  {sha256(path)}  {path.name}")
    if not problems and sha256(dest / "manifest.json") != sha256(
            source / "manifest.json"):
        problems = ["published manifest differs from repository corpus/v1"]
    for p in problems:
        print(f"PROBLEM: {p}")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Build or check reconciliation.json for the local Cast3M 2026 notices.

    python3 inventory/notices-2026/build.py          # check, offline
    python3 inventory/notices-2026/build.py --check  # check, offline
    python3 inventory/notices-2026/build.py --write  # regenerate

Metadata only: notice file names, SHA-256 digests, Rust dispatch status and
mapping to the v1 baseline item IDs. Notice bytes are hashed and never stored
or copied. No compatibility credit is given.

A hit in the Rust lookup is not coverage: see dispatch() for the statuses.
"""
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
ARCHIVE = Path(
    str(Path.home()) + "/.local/share/gibiane-benchmark/"
    "cast3m-2026-macos-arm64-dd882fe9"
)
RUST_OPS = ROOT / "crates/gibiane-interp/src/ops/mod.rs"
COVERAGE = HERE.parent / "coverage-v1.json"
INVENTORY = HERE / "reconciliation.json"

EXPECTED_NOTICES = 1099
EXPECTED_V1_ITEMS = 207
DIGEST = re.compile(r"[0-9a-f]{64}\Z")

# Both lists were reviewed by hand against the notices. A name absent from them
# that the four-letter rule reaches counts as a collision, unless ops::find()
# refuses it by name (COLLISIONS).
INTENDED_ALIASES = {"PASAPAS": "PASA"}
# Same name as one of our operators, but the notice describes another operation.
SEMANTIC_CONFLICTS = frozenset({"PREC", "DIAG"})

STATUSES = (
    "exact_match",
    "exact_name_semantic_conflict",
    "intended_four_letter_alias",
    "refused_prefix_collision",
    "four_letter_prefix_collision",
    "not_in_rust",
)


class Invalid(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Invalid(message)


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 16), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_sha256sums(data):
    """Return notice/<file> digests from SHA256SUMS, rejecting bad lines."""
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        raise Invalid("SHA256SUMS is not UTF-8") from None
    manifest = {}
    for number, line in enumerate(text.splitlines(), 1):
        if not line:
            continue
        match = re.fullmatch(r"([0-9a-f]{64})  (.+)", line)
        require(match, f"malformed SHA256SUMS line {number}")
        digest, path = match.groups()
        if not path.startswith("notice/"):
            continue
        name = path[len("notice/"):]
        require(
            name.endswith(".notice") and "/" not in name and name != ".notice",
            f"unexpected notice path in SHA256SUMS line {number}: {path}",
        )
        require(name not in manifest, f"duplicate notice entry in SHA256SUMS: {name}")
        manifest[name] = digest
    return manifest


def read_archive(archive_dir):
    """Read the specification metadata and file digests, never file bodies."""
    archive_dir = Path(archive_dir)
    inv_bytes = (archive_dir / "inventory.json").read_bytes()
    sums_bytes = (archive_dir / "SHA256SUMS").read_bytes()
    manifest = parse_sha256sums(sums_bytes)
    notice_dir = archive_dir / "notice"
    digests = {}
    for path in sorted(notice_dir.iterdir(), key=lambda p: p.name):
        require(
            path.is_file() and path.name.endswith(".notice"),
            f"unexpected entry in notice directory: {path.name}",
        )
        digests[path.name] = sha256_file(path)
    return {
        "inventory": inv_bytes,
        "sums": sums_bytes,
        "manifest": manifest,
        "digests": digests,
    }


def parse_rust_dispatch(text):
    """Registered, unavailable and refused names from the Rust ops registry."""
    block = re.search(r"const\s+OPERATORS[^=]*=\s*&\[(.*?)\n\];", text, re.S)
    require(block, "OPERATORS table not found in Rust dispatch source")
    registered = set(re.findall(r'(?:op|infix)\("([^"]+)"', block.group(1)))
    require(registered, "no registered operators found in Rust dispatch source")
    unavailable_block = re.search(r"const\s+MISSING[^=]*=\s*&\[(.*?)\];", text, re.S)
    unavailable = (
        set(re.findall(r'"([^"]+)"', unavailable_block.group(1)))
        if unavailable_block
        else set()
    )
    refused_block = re.search(r"const\s+COLLISIONS[^=]*=\s*&\[(.*?)\];", text, re.S)
    require(refused_block, "COLLISIONS table not found in Rust dispatch source")
    refused = set(re.findall(r'"([^"]+)"', refused_block.group(1)))
    return registered, unavailable, refused


def raw_lookup(name, registered, unavailable, refused):
    """Mirror ops::find: exact name, else first four letters (PREC exact only).

    Returns the lookup kind and the registry name it lands on, or None. A name
    of COLLISIONS is refused; the target is the operator it would have reached.
    """
    word = name.upper()
    if word in registered:
        return "exact", word
    if len(word) >= 4:
        short = word[:4].rstrip()
        if word in refused:
            require(short in registered, f"{word} is refused but collides with nothing")
            return "refused", short
        if short != "PREC":
            if short in registered:
                return "first_four", short
            if short in unavailable:
                return "unavailable", short
    return "none", None


def dispatch(name, registered, unavailable, refused):
    """Return dispatch_status, raw lookup kind and raw lookup target."""
    word = name.upper()
    kind, target = raw_lookup(name, registered, unavailable, refused)
    if kind == "exact":
        status = (
            "exact_name_semantic_conflict"
            if word in SEMANTIC_CONFLICTS
            else "exact_match"
        )
    elif kind == "first_four":
        status = (
            "intended_four_letter_alias"
            if INTENDED_ALIASES.get(word) == target
            else "four_letter_prefix_collision"
        )
    elif kind == "refused":
        status = "refused_prefix_collision"
    else:
        status = "not_in_rust"
    return status, kind, target


def parse_v1(coverage_bytes):
    try:
        data = json.loads(coverage_bytes.decode("utf-8"))
    except (UnicodeDecodeError, ValueError) as error:
        raise Invalid(f"coverage-v1.json is not valid JSON: {error}") from None
    require(isinstance(data, dict), "coverage-v1.json must be an object")
    items = data.get("items")
    require(isinstance(items, list), "coverage-v1.json items must be a list")
    require(
        len(items) == EXPECTED_V1_ITEMS,
        f"expected {EXPECTED_V1_ITEMS} v1 items, found {len(items)}",
    )
    seen = set()
    for item in items:
        require(isinstance(item, dict), "v1 item must be an object")
        for field in ("id", "name"):
            value = item.get(field)
            require(
                isinstance(value, str) and value.strip(),
                f"v1 item has no non-empty {field}",
            )
        require(item["id"] not in seen, f"duplicate v1 id: {item['id']}")
        seen.add(item["id"])
    return items


def build_document(archive, rust_bytes, coverage_bytes):
    try:
        inventory = json.loads(archive["inventory"].decode("utf-8"))
    except (UnicodeDecodeError, ValueError) as error:
        raise Invalid(f"inventory.json is not valid JSON: {error}") from None
    require(isinstance(inventory, dict), "inventory.json must be an object")
    archive_sha = inventory.get("sha256")
    require(
        isinstance(archive_sha, str) and DIGEST.fullmatch(archive_sha),
        "inventory.json sha256 must be 64 lowercase hex characters",
    )
    counts = inventory.get("counts")
    require(isinstance(counts, dict), "inventory.json counts must be an object")
    expected = counts.get("notice")
    require(
        type(expected) is int and expected == EXPECTED_NOTICES,
        f"inventory.json counts.notice must be {EXPECTED_NOTICES}",
    )

    manifest = archive["manifest"]
    digests = archive["digests"]
    require(
        len(manifest) == EXPECTED_NOTICES,
        f"SHA256SUMS lists {len(manifest)} notice files, expected {EXPECTED_NOTICES}",
    )
    require(
        len(digests) == EXPECTED_NOTICES,
        f"notice directory holds {len(digests)} files, expected {EXPECTED_NOTICES}",
    )
    require(
        set(manifest) == set(digests),
        "notice directory files and SHA256SUMS entries differ",
    )
    for filename in sorted(manifest):
        require(
            digests[filename] == manifest[filename],
            f"SHA-256 mismatch for notice file: {filename}",
        )

    try:
        rust_text = rust_bytes.decode("utf-8")
    except UnicodeDecodeError:
        raise Invalid("Rust dispatch source is not UTF-8") from None
    registered, unavailable, refused = parse_rust_dispatch(rust_text)
    items = parse_v1(coverage_bytes)

    notices_by_upper = {}
    names_by_file = {}
    for filename in sorted(manifest):
        name = filename[:-len(".notice")]
        upper = name.upper()
        require(upper not in notices_by_upper, f"duplicate notice name: {name}")
        notices_by_upper[upper] = name
        names_by_file[filename] = name

    v1_by_upper = defaultdict(list)
    for item in items:
        v1_by_upper[item["name"].upper()].append(item["id"])

    entries = []
    for filename in sorted(manifest, key=lambda f: (f[:-len(".notice")].upper(), f)):
        name = names_by_file[filename]
        status, kind, target = dispatch(name, registered, unavailable, refused)
        entries.append(
            {
                "name": name,
                "file": filename,
                "sha256": manifest[filename],
                "dispatch_status": status,
                "raw_rust_lookup_kind": kind,
                "raw_rust_lookup_target": target,
                "v1_ids": sorted(v1_by_upper.get(name.upper(), [])),
            }
        )

    v1_rows = []
    for item in items:
        key = item["name"].upper()
        notice_name = notices_by_upper.get(key)
        matches = [notice_name] if notice_name is not None else []
        if notice_name is None:
            match = "no_notice_match"
        elif len(v1_by_upper[key]) > 1:
            match = "shared_name_ambiguous"
        else:
            match = "name_match"
        v1_rows.append(
            {
                "v1_id": item["id"],
                "name": item["name"],
                "match": match,
                "notices": matches,
            }
        )

    by_status = Counter(e["dispatch_status"] for e in entries)
    archive_name = inventory.get("archive")
    source = {
        "archive_sha256": archive_sha,
        "inventory_json_sha256": sha256_bytes(archive["inventory"]),
        "sha256sums_sha256": sha256_bytes(archive["sums"]),
        "rust_dispatch": {
            "file": "crates/gibiane-interp/src/ops/mod.rs",
            "sha256": sha256_bytes(rust_bytes),
            "registered_operators": len(registered),
        },
        "coverage": {
            "file": "inventory/coverage-v1.json",
            "sha256": sha256_bytes(coverage_bytes),
        },
    }
    if isinstance(archive_name, str) and archive_name.strip():
        source["archive"] = archive_name

    return {
        "schema_version": 2,
        "inventory": "cast3m-2026-notices-reconciliation",
        "version": 2,
        "metadata_only": True,
        "notice_text_copied": False,
        "compatibility_credit": "none",
        "oracle": "BLOCKED",
        "source": source,
        "dispatch_method": (
            "raw_rust_lookup_* mirrors ops::find(): exact uppercase operator "
            "name, else the first four characters for names of at least four "
            "letters (PREC is exact only), including MISSING names. Names of "
            "COLLISIONS are refused; their target is the unrelated operator "
            "that the four-letter rule would have run. "
            "dispatch_status reviews each hit: only exact_match and "
            "intended_four_letter_alias reach the operation of the same name; "
            "semantic conflicts reach a different one, and so would an "
            "unrefused prefix collision."
        ),
        "denominators": {
            "notice_files": len(entries),
            "v1_items": len(v1_rows),
            "dispatch_status": {status: by_status[status] for status in STATUSES},
            "intended_name_dispatch": (
                by_status["exact_match"] + by_status["intended_four_letter_alias"]
            ),
            "raw_lookup_hits": sum(
                e["raw_rust_lookup_kind"] in ("exact", "first_four") for e in entries
            ),
            "v1_items_with_notice": sum(bool(row["notices"]) for row in v1_rows),
            "v1_items_by_match": dict(
                sorted(Counter(row["match"] for row in v1_rows).items())
            ),
            "rule": (
                "Notice files (1,099) and v1 baseline items (207) are separate "
                "denominators and are never summed."
            ),
        },
        "notices": entries,
        "v1_reconciliation": v1_rows,
    }


def render(document):
    return (json.dumps(document, ensure_ascii=False, indent=1) + "\n").encode()


def check(archive_dir=ARCHIVE, rust_ops=RUST_OPS, coverage=COVERAGE, inventory=INVENTORY):
    archive = read_archive(archive_dir)
    document = build_document(
        archive, Path(rust_ops).read_bytes(), Path(coverage).read_bytes()
    )
    actual = Path(inventory).read_bytes()
    require(
        render(document) == actual,
        "reconciliation.json differs from its inputs (run build.py --write)",
    )
    return document


def main(argv):
    require(
        argv in ([], ["--check"], ["--write"]),
        "usage: build.py [--check | --write]",
    )
    if argv == ["--write"]:
        archive = read_archive(ARCHIVE)
        document = build_document(
            archive, RUST_OPS.read_bytes(), COVERAGE.read_bytes()
        )
        INVENTORY.write_bytes(render(document))
    document = check()
    print("OK", json.dumps(document["denominators"], sort_keys=True))


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except (Invalid, OSError, ValueError, KeyError) as error:
        print(f"FAIL: {error}", file=sys.stderr)
        sys.exit(1)

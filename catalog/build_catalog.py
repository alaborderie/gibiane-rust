#!/usr/bin/env python3
"""Validate and summarize the shared metadata-only Cast3M dgibi catalog-v1 (stdlib only)."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import stat
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHARED_DIR = Path(str(Path.home()) + "/.local/share/gibiane-benchmark/catalog-v1")
TREE_SHA = "66c53ced90cd00ae9cda59f99693a7b8d7daca39"
TREE_URL = (
    "https://api.github.com/repos/cast3m/cast3m/git/trees/"
    f"{TREE_SHA}?recursive=1"
)
TREE_RESPONSE_SHA256 = "3646fbf8857be15f8851edea969276156966ad9fed5142d6a18af059a4cb89ed"
TREE_RESPONSE_BYTES = 2575540
TOTAL_TREE_ENTRIES = 9136
DGIBI_DIR_SHA = "fa94ab5eeda47013ef68888b17cd613661a55fc5"
DGIBI_COUNT = 1300
MIXED_COUNT = 241
LOWER_COUNT = 1059
REFERENCE_COUNTS = {
    "reference_a_cea_web_examples_index": 1578,
    "reference_b_cea_2023_test_case_classification_pdf": 1457,
    "reference_c_github_tree_snapshot": 1300,
}
SENTINELS = [
    ("dgibi/A1DDL.dgibi", "30ec626600f5d6b6276307413ed283a71378ec2a", 4194),
    ("dgibi/ASSI_01.dgibi", "72dec0038b03f7a5e90133b98c1716e37d8e620f", 4491),
    ("dgibi/BINGHAMp.dgibi", "5fe4ee2e3270600ae8aab97b4e6b64e4ef7b8efb", 5938),
    ("dgibi/CORF1.dgibi", "a289cbef737e38dc8c84d7aca1f986f002192443", 2559),
    ("dgibi/Cast_test_RelaCoq.dgibi", "168034f7b0d88137bdae13fe319955377e15ad3b", 2712),
    ("dgibi/Cast_test_RelaPout.dgibi", "063ef047721d8a6a293dac4cf6550526c2f9147b", 3366),
    ("dgibi/Comte-Bellot.dgibi", "904bb5c1fb3511d9739076fd5e2068d8113ca19e", 14853),
    ("dgibi/Contact2D.dgibi", "54b08e389b20a28fc0075c4460b4a7454e0bc85a", 9580),
    ("dgibi/Contact2Djeu.dgibi", "96513105dd4e0e20a4d916d05e2e586dd565b50a", 9648),
    ("dgibi/Contact2Djeufaible.dgibi", "4ec3ae1a028170d3f0eea47ceb40ba3813d4138b", 9646),
]
STAGES = ("inventory", "parse", "execute", "internal_assertions", "oracle_numeric_compare")
STATUS = "inventoried_blocked_source"
REASON = "source_rights_and_version_unverified_prefer_official_distribution"
INITIAL_STAGES = {"blocked", "not_run"}
ALLOWED_STAGES = ["not_run", "blocked", "pass", "fail"]
ENTRY_KEYS = {"path", "blob_sha1", "size_bytes", "status", "reason", "stages"}
FORBIDDEN_KEYS = {"content", "contents", "text", "body", "source", "code", "data"}
SHA1 = re.compile(r"^[0-9a-f]{40}$")
SHA256 = re.compile(r"^[0-9a-f]{64}$")
SHARED_FILES = {"catalog-v1.json", "README.md", "SHA256SUMS"}
REPO_FILES = {"catalog-v1.json", "README.md", "build_catalog.py"}


class CatalogError(ValueError):
    pass


def need(ok: bool, msg: str) -> None:
    if not ok:
        raise CatalogError(msg)


def is_int(value) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def parse_json(path: Path, label: str):
    try:
        return path.read_bytes()
    except FileNotFoundError:
        raise CatalogError(f"{label} not found: {path}") from None


def validate_provenance(doc: dict) -> None:
    need(doc.get("catalog_id") == "catalog-v1", "catalog_id must be catalog-v1")
    need(doc.get("schema_version") == 1, "schema_version must be 1")
    need(doc.get("metadata_only") is True, "metadata_only must be true")
    rights = doc.get("source_rights")
    need(isinstance(rights, dict), "source_rights must be an object")
    need(rights.get("official_release_version_established") is False,
         "official release version must not be established")
    need(rights.get("reuse_redistribution_rights_established") is False,
         "reuse/redistribution rights must not be established")
    need(rights.get("authorized_distribution_required_for_execution") is True,
         "authorized distribution must be required for execution")
    text = str(rights.get("statement", "")).lower()
    need("neither" in text and "official cast3m release version" in text
         and "redistribution rights" in text,
         "source_rights.statement must disclaim version and redistribution rights")
    prov = doc.get("fetch_provenance")
    need(isinstance(prov, dict), "fetch_provenance must be an object")
    need(prov.get("repository_cloned") is False, "repository_cloned must be false")
    need(is_int(prov.get("source_files_fetched")) and prov["source_files_fetched"] == 0,
         "source_files_fetched must be 0")
    need(is_int(prov.get("blob_contents_fetched")) and prov["blob_contents_fetched"] == 0,
         "blob_contents_fetched must be 0")
    need(prov.get("response_body_sha256") == TREE_RESPONSE_SHA256,
         "tree metadata response SHA-256 mismatch")
    need(is_int(prov.get("response_body_bytes")) and prov["response_body_bytes"] == TREE_RESPONSE_BYTES,
         "tree metadata response byte count mismatch")
    calls = prov.get("network_calls")
    need(isinstance(calls, list) and len(calls) == 1, "exactly one metadata API call expected")
    call = calls[0]
    need(isinstance(call, dict) and call.get("method") == "GET", "metadata call must be GET")
    need(call.get("url") == TREE_URL, "metadata call URL mismatch")
    need(call.get("content_kind") == "git_tree_metadata_only",
         "metadata call must be git_tree_metadata_only")
    snap = doc.get("source_snapshot")
    need(isinstance(snap, dict), "source_snapshot must be an object")
    need(snap.get("repository") == "cast3m/cast3m", "repository mismatch")
    need(snap.get("tree_sha") == TREE_SHA, "tree SHA mismatch")
    need(snap.get("truncated") is False, "tree response must not be truncated")
    need(is_int(snap.get("total_tree_entries")) and snap["total_tree_entries"] == TOTAL_TREE_ENTRIES,
         "total tree entry count mismatch")
    dgibi = snap.get("dgibi_directory")
    need(isinstance(dgibi, dict), "source_snapshot.dgibi_directory must be an object")
    need(dgibi.get("path") == "dgibi", "dgibi directory path mismatch")
    need(dgibi.get("git_tree_sha1") == DGIBI_DIR_SHA, "dgibi tree SHA mismatch")
    need(dgibi.get("mode") == "040000", "dgibi tree mode mismatch")
    for key, expected in (("dgibi_file_count", DGIBI_COUNT), ("companion_file_count", 0),
                          ("entry_count", DGIBI_COUNT)):
        need(is_int(dgibi.get(key)) and dgibi[key] == expected, f"dgibi_directory.{key} mismatch")


def validate_ladder(doc: dict) -> None:
    ladder = doc.get("verification_ladder")
    need(isinstance(ladder, dict), "verification_ladder must be an object")
    need(ladder.get("schema") == "five_stage_v1", "ladder schema must be five_stage_v1")
    need(tuple(ladder.get("stage_order", [])) == STAGES, "ladder stage_order mismatch")
    defs = ladder.get("stages")
    need(isinstance(defs, dict) and tuple(defs) == STAGES, "ladder stage definitions mismatch")
    for stage in STAGES:
        item = defs[stage]
        need(isinstance(item, dict) and str(item.get("meaning", "")).strip()
             and str(item.get("pass_requires", "")).strip(), f"stage {stage} definition incomplete")
    need(ladder.get("allowed_stage_statuses") == ALLOWED_STAGES, "allowed_stage_statuses mismatch")
    rules = ladder.get("rules")
    need(isinstance(rules, list) and rules, "ladder rules missing")
    joined = " ".join(rules).lower()
    need("pass on mere execution is forbidden" in joined and "every entry tracks all five stages" in joined,
         "ladder rules must forbid PASS on mere execution and require all five stages")


def validate_entries(doc: dict):
    entries = doc.get("entries")
    need(isinstance(entries, list) and len(entries) == DGIBI_COUNT, "entries must contain 1300 items")
    paths, lowers, blobs = set(), set(), set()
    counts = Counter()
    previous = None
    for index, entry in enumerate(entries):
        label = f"entries[{index}]"
        need(isinstance(entry, dict), f"{label} must be an object")
        need(not (FORBIDDEN_KEYS & set(entry)), f"{label} contains non-metadata content fields")
        need(set(entry) == ENTRY_KEYS, f"{label} keys mismatch: {sorted(entry)}")
        path = entry["path"]
        need(isinstance(path, str) and path.startswith("dgibi/") and ".." not in path.split("/"),
             f"{label}.path invalid")
        need(path.lower().endswith(".dgibi"), f"{label}.path must end in case-insensitive .dgibi")
        need(path not in paths and path.lower() not in lowers, f"duplicate path: {path}")
        need(previous is None or previous < path, f"entries must be sorted by exact path at {path}")
        previous = path
        paths.add(path)
        lowers.add(path.lower())
        blob = entry["blob_sha1"]
        need(isinstance(blob, str) and SHA1.fullmatch(blob) is not None, f"{label}.blob_sha1 invalid")
        need(blob not in blobs, f"duplicate blob SHA-1: {blob}")
        blobs.add(blob)
        need(is_int(entry["size_bytes"]) and entry["size_bytes"] >= 0, f"{label}.size_bytes invalid")
        need(entry["status"] == STATUS, f"{label}.status must be {STATUS}")
        need(entry["reason"] == REASON, f"{label}.reason must be {REASON}")
        stages = entry["stages"]
        need(isinstance(stages, dict) and tuple(stages) == STAGES, f"{label}.stages mismatch")
        for stage in STAGES:
            status = stages[stage]
            need(status in INITIAL_STAGES, f"{label}.stages.{stage} must be blocked or not_run")
            counts[stage, status] += 1
    return entries, counts


def validate_references(doc: dict, entry_count: int) -> None:
    refs_wrap = doc.get("reference_counts")
    need(isinstance(refs_wrap, dict), "reference_counts must be an object")
    need(not ({"total", "sum", "combined"} & set(refs_wrap)), "reference counts must never be summed")
    need("never summed" in str(refs_wrap.get("rule", "")).lower(),
         "reference_counts.rule must state counts are never summed")
    refs = refs_wrap.get("references")
    need(isinstance(refs, dict) and set(refs) == set(REFERENCE_COUNTS), "reference set mismatch")
    for name, expected in REFERENCE_COUNTS.items():
        ref = refs[name]
        need(isinstance(ref, dict) and is_int(ref.get("count")) and ref["count"] == expected,
             f"{name}.count must be {expected}")
        need(not ({"total", "sum", "combined"} & set(ref)), f"{name} must not contain summed fields")
    ref_c = refs["reference_c_github_tree_snapshot"]
    need(ref_c.get("tree_sha") == TREE_SHA, "reference C tree SHA mismatch")
    need(ref_c.get("count") == entry_count, "reference C count must equal entry count")
    need(ref_c.get("companion_files") == 0, "reference C companion_files must be 0")
    need(refs["reference_a_cea_web_examples_index"].get("retrieval_status")
         == "http_403_from_linux_at_catalog_generation", "reference A HTTP 403 status missing")
    need(refs["reference_b_cea_2023_test_case_classification_pdf"].get("year") == 2023,
         "reference B year must be 2023")
    integrity = refs_wrap.get("denominator_integrity")
    need(isinstance(integrity, dict), "denominator_integrity must be an object")
    need(integrity.get("reference_counts_kept_separate") is True,
         "reference denominators must be kept separate")
    need(integrity.get("summed_total_defined") is False, "summed total must not be defined")
    need(integrity.get("reconciliation_status") == "not_attempted",
         "reconciliation status must be not_attempted")


def validate_casing(doc: dict, entries: list[dict]) -> None:
    audit = doc.get("filename_casing_audit")
    need(isinstance(audit, dict), "filename_casing_audit must be an object")
    need(audit.get("case_preserved_from_git_tree") is True, "case preservation flag must be true")
    mixed = [e for e in entries if e["path"] != e["path"].lower()]
    lower = [e for e in entries if e["path"] == e["path"].lower()]
    need(audit.get("mixed_case_filename_count") == len(mixed) == MIXED_COUNT,
         "mixed case filename count mismatch")
    need(audit.get("lowercase_filename_count") == len(lower) == LOWER_COUNT,
         "lowercase filename count mismatch")
    need(audit.get("case_insensitive_path_collisions") == 0, "case-insensitive collisions must be 0")
    need(audit.get("case_insensitive_extension_count") == DGIBI_COUNT,
         "case-insensitive extension count mismatch")
    examples = audit.get("mixed_case_examples")
    need(isinstance(examples, list) and len(examples) == len(SENTINELS),
         "mixed_case_examples count mismatch")
    by_path = {e["path"]: e for e in entries}
    for example, (path, blob, size) in zip(examples, SENTINELS):
        need(isinstance(example, dict) and example.get("path") == path
             and example.get("blob_sha1") == blob and example.get("size_bytes") == size,
             f"casing sentinel mismatch: {path}")
        entry = by_path.get(path)
        need(entry is not None and entry["blob_sha1"] == blob and entry["size_bytes"] == size,
             f"casing sentinel entry mismatch: {path}")
    companions = doc.get("companion_files")
    need(isinstance(companions, list) and len(companions) == 0, "companion_files must be empty")


def load_and_validate(catalog_path: Path):
    raw = parse_json(catalog_path, "catalog")
    try:
        doc = json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise CatalogError(f"invalid catalog JSON at {catalog_path}: {exc}") from None
    need(isinstance(doc, dict), "catalog root must be a JSON object")
    validate_provenance(doc)
    validate_ladder(doc)
    entries, counts = validate_entries(doc)
    validate_references(doc, len(entries))
    validate_casing(doc, entries)
    enum = doc.get("entry_status_enum")
    need(isinstance(enum, dict) and STATUS in enum and str(enum[STATUS]).strip(),
         "entry_status_enum must document inventoried_blocked_source")
    defaults = doc.get("entry_defaults")
    need(isinstance(defaults, dict) and defaults.get("status") == STATUS
         and defaults.get("reason") == REASON
         and defaults.get("stages") == {s: "blocked" for s in STAGES},
         "entry_defaults mismatch")
    return doc, raw, sha256(raw), entries, counts


def parse_sha256sums(path: Path) -> dict[str, str]:
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except FileNotFoundError:
        raise CatalogError(f"checksum file not found: {path}") from None
    out: dict[str, str] = {}
    for line in lines:
        if not line.strip():
            continue
        parts = line.split(maxsplit=1)
        need(len(parts) == 2, f"malformed checksum line: {line!r}")
        digest, name = parts
        name = name.lstrip("*")
        need(SHA256.fullmatch(digest) is not None, f"malformed checksum digest: {digest!r}")
        need("/" not in name and name not in {".", "..", ""}, f"bad checksum filename: {name!r}")
        need(name not in out, f"duplicate checksum entry: {name}")
        out[name] = digest
    return out


def verify_shared(shared: Path, raw: bytes, readme: bytes, digest: str, readme_digest: str) -> None:
    need(shared.is_dir(), f"shared catalog directory not found: {shared}")
    names = {p.name for p in shared.iterdir()}
    need(names == SHARED_FILES and all(p.is_file() for p in shared.iterdir()),
         f"shared directory contents mismatch: {sorted(names)}")
    shared_catalog = (shared / "catalog-v1.json").read_bytes()
    shared_readme = (shared / "README.md").read_bytes()
    need(shared_catalog == raw and sha256(shared_catalog) == digest,
         "shared catalog-v1.json does not match repository mirror SHA-256")
    need(shared_readme == readme and sha256(shared_readme) == readme_digest,
         "shared README.md does not match repository mirror SHA-256")
    sums = parse_sha256sums(shared / "SHA256SUMS")
    need(set(sums) == {"catalog-v1.json", "README.md"}, "SHA256SUMS entries mismatch")
    need(sums["catalog-v1.json"] == digest, "SHA256SUMS catalog digest mismatch")
    need(sums["README.md"] == readme_digest, "SHA256SUMS README digest mismatch")
    for name in SHARED_FILES:
        mode = stat.S_IMODE((shared / name).stat().st_mode)
        need(mode & 0o222 == 0, f"shared file {name} must be non-writable, mode={oct(mode)}")


def verify_repo_layout(catalog_dir: Path) -> None:
    children = list(catalog_dir.iterdir())
    need(all(p.is_file() for p in children), "catalog/ must contain only files")
    names = {p.name for p in children}
    need(names == REPO_FILES, f"repository catalog/ files mismatch: {sorted(names)}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="verify shared read-only publication")
    parser.add_argument("--catalog", type=Path, default=HERE / "catalog-v1.json")
    parser.add_argument("--readme", type=Path, default=HERE / "README.md")
    parser.add_argument("--shared-dir", type=Path, default=SHARED_DIR)
    args = parser.parse_args(argv)
    try:
        doc, raw, digest, entries, counts = load_and_validate(args.catalog)
        verify_repo_layout(args.catalog.parent)
        if args.verify:
            try:
                readme = args.readme.read_bytes()
            except FileNotFoundError:
                raise CatalogError(f"README not found: {args.readme}") from None
            verify_shared(args.shared_dir, raw, readme, digest, sha256(readme))
    except CatalogError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    refs = doc["reference_counts"]["references"]
    print(f"catalog: {args.catalog}")
    print(f"sha256:  {digest}")
    print(f"entries: {len(entries)} dgibi files (case-insensitive .dgibi extension)")
    print(f"blob_sha1_unique: {len({e['blob_sha1'] for e in entries})}")
    audit = doc["filename_casing_audit"]
    print(f"casing: mixed_case={audit['mixed_case_filename_count']} "
          f"lowercase={audit['lowercase_filename_count']} "
          f"ci_collisions={audit['case_insensitive_path_collisions']}")
    print("reference counts (kept separate, never summed):")
    for name, ref in refs.items():
        print(f"  {name}: {ref['count']}")
    print(f"companion files in dgibi/: {len(doc['companion_files'])}")
    rights = doc["source_rights"]
    print(f"source rights: official_version_established={rights['official_release_version_established']} "
          f"reuse_rights_established={rights['reuse_redistribution_rights_established']}")
    prov = doc["fetch_provenance"]
    print(f"fetch provenance: source_files_fetched={prov['source_files_fetched']} "
          f"blob_contents_fetched={prov['blob_contents_fetched']} "
          f"repository_cloned={prov['repository_cloned']}")
    print(f"entry status: {STATUS} ({REASON})")
    for stage in STAGES:
        states = sorted({s for st, s in counts if st == stage})
        print(f"  stage {stage}: " + ", ".join(f"{s}={counts[stage, s]}" for s in states))
    if args.verify:
        print(f"shared copy: {args.shared_dir} (byte-identical, read-only, SHA256SUMS verified)")
        print("VERIFY OK")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

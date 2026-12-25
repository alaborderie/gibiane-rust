#!/usr/bin/env python3
"""Build or check notices-v1.json from the recorded observations and coverage-v1.

    python3 inventory/public-notices/build.py          # check, offline
    python3 inventory/public-notices/build.py --write  # regenerate

Names are matched to v1 IDs by spelling only. No match is compatibility evidence.
"""
import hashlib
import json
import re
import sys
from collections import Counter
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

HERE = Path(__file__).resolve().parent
OBSERVATIONS = HERE / "observations-2026-12-24.json"
INVENTORY = HERE / "notices-v1.json"
COVERAGE = HERE.parent / "coverage-v1.json"

HOST = "www-cast3m.cea.fr"
NAME = re.compile(r"@?[A-Za-z][A-Za-z0-9_]*")
QUERY_KEYS = {"id", "mode", "restricted_to", "query", "links"}
TOP_KEYS = {"schema_version", "observed_on", "channel", "direct_requests", "queries"}


class Invalid(Exception):
    pass


def require(condition, message):
    if not condition:
        raise Invalid(message)


def classify(url):
    """Return (kind, name) for an official link; name is None for an index page."""
    parts = urlsplit(url)
    require(parts.scheme in ("http", "https") and parts.netloc == HOST,
            f"not an official link: {url}")
    data = re.fullmatch(r"/data/notice/(\w+)\.notice", parts.path)
    if data and not parts.query:
        return "notice", data.group(1)
    require(parts.path == "/index.php", f"unexpected path: {url}")
    query = parse_qs(parts.query)
    page = query.get("page", [None])[0]
    if page in ("notices", "notices_classees"):
        kind, key = "notice", "notice"
    elif page == "procedures":
        kind, key = "procedure_page", "procedure"
    else:
        raise Invalid(f"not a notice or procedure link: {url}")
    values = query.get(key, [])
    if not values:
        return "index", None
    require(len(values) == 1 and NAME.fullmatch(values[0]), f"bad name: {url}")
    return kind, values[0]


def collect(observations):
    require(set(observations) == TOP_KEYS, "unexpected or missing observation field")
    require(observations["schema_version"] == 1, "unknown observation schema")
    seen_queries = set()
    groups = {"notice": {}, "procedure_page": {}}
    index_links = set()
    for query in observations["queries"]:
        require(set(query) == QUERY_KEYS, "a query holds only its identity and links")
        require(query["id"] not in seen_queries, f"duplicate query id {query['id']}")
        seen_queries.add(query["id"])
        for url in query["links"]:
            kind, name = classify(url)
            if kind == "index":
                index_links.add(url)
                continue
            entry = groups[kind].setdefault(name.upper(), {"spellings": set(), "links": set(), "queries": set()})
            entry["spellings"].add(name)
            entry["links"].add(url)
            entry["queries"].add(query["id"])
    return groups, sorted(index_links)


def reconcile(items, notices):
    """One row per v1 item. A row never says anything about behaviour."""
    by_name = Counter(item["name"].upper() for item in items)
    rows = []
    for item in items:
        name = item["name"]
        key = name.upper()
        head = name.split("-")[0].upper()
        is_keyword = "-" not in name and name != name.lower()
        candidates = []
        if is_keyword and key in notices:
            match = "shared_name_ambiguous" if by_name[key] > 1 else "name_match"
            candidates = [key]
        elif is_keyword:
            match = "no_notice_observed"
        elif head in notices and head == name.split("-")[0]:
            match = "variant_ambiguous"
            candidates = [head]
        else:
            match = "not_a_keyword"
        rows.append({"v1_id": item["id"], "match": match, "notice_candidates": candidates})
    return rows


def build(observations_bytes, coverage):
    groups, index_links = collect(json.loads(observations_bytes))
    items = coverage["items"]
    ids = [item["id"] for item in items]
    require(len(ids) == len(set(ids)), "duplicate v1 id")
    rows = reconcile(items, groups["notice"])
    matched = {name for row in rows for name in row["notice_candidates"]}

    def entries(kind):
        return [{"name": name,
                 "spellings": sorted(entry["spellings"]),
                 "links": sorted(entry["links"]),
                 "observed_in": sorted(entry["queries"])}
                for name, entry in sorted(groups[kind].items())]

    identity = "".join(f"{item['id']}\t{item['name']}\n" for item in items)
    return {
        "schema_version": 1,
        "inventory": "cast3m-public-notices",
        "version": 1,
        "compatibility_credit": "none",
        "page_content_retrieved": False,
        "observations": {"file": OBSERVATIONS.name,
                         "sha256": hashlib.sha256(observations_bytes).hexdigest()},
        "v1_identity_sha256": hashlib.sha256(identity.encode()).hexdigest(),
        "denominators": {
            "official_notice_total": None,
            "observed_notice_names": len(groups["notice"]),
            "observed_notice_names_without_v1_candidate": len(set(groups["notice"]) - matched),
            "observed_procedure_pages": len(groups["procedure_page"]),
            "v1_items": len(items),
            "v1_items_by_match": dict(sorted(Counter(row["match"] for row in rows).items())),
        },
        "index_links": index_links,
        "notices": entries("notice"),
        "procedure_pages": entries("procedure_page"),
        "v1_reconciliation": rows,
    }


def render(document):
    return (json.dumps(document, ensure_ascii=False, indent=1) + "\n").encode()


def check(observations_bytes, coverage, inventory_bytes):
    require(render(build(observations_bytes, coverage)) == inventory_bytes,
            "notices-v1.json differs from its inputs (run build.py --write)")


def main(argv):
    require(argv in ([], ["--write"]), "usage: build.py [--write]")
    observations = OBSERVATIONS.read_bytes()
    coverage = json.loads(COVERAGE.read_text(encoding="utf-8"))
    if argv:
        INVENTORY.write_bytes(render(build(observations, coverage)))
    check(observations, coverage, INVENTORY.read_bytes())
    print("OK", json.dumps(json.loads(INVENTORY.read_bytes())["denominators"]))


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except (Invalid, OSError, ValueError, KeyError) as error:
        print(f"FAIL: {error}", file=sys.stderr)
        sys.exit(1)

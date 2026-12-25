#!/usr/bin/env python3
"""Validate and summarize the versioned Gibiane/Cast3M coverage inventory (stdlib only)."""

from __future__ import annotations

import argparse
import json
import sys
from itertools import zip_longest
from pathlib import Path

EXPECTED_STATUSES = [
    "not_implemented",
    "implemented_unverified",
    "verified_analytical",
    "verified_oracle",
    "blocked_oracle",
    "failed",
    "excluded",
]

VERIFIED_STATUSES = ("verified_analytical", "verified_oracle")
IMPLEMENTED_STATUSES = ("implemented_unverified", "verified_analytical", "verified_oracle")
DENOMINATOR_ALWAYS_INCLUDED = ("failed", "excluded", "blocked_oracle", "not_implemented")

REQUIRED_DOMAINS = (
    "language_control",
    "objects",
    "procedures",
    "operators_fields",
    "meshing",
    "solvers",
    "materials_constitutive",
    "nonlinear",
    "thermal",
    "dynamics",
    "couplings",
    "formats_io",
    "visualization",
    "negative_and_edge_cases",
)

INVENTORY_DIR = Path(__file__).resolve().parent
DEFAULT_INVENTORY_PATH = INVENTORY_DIR / "coverage-v1.json"
DEFAULT_BASELINE_PATH = INVENTORY_DIR / "baseline-v1.json"
DEFAULT_COVERAGE_MD_PATH = INVENTORY_DIR / "COVERAGE.md"


class InventoryError(ValueError):
    """Raised when the inventory violates the coverage schema or accounting rules."""


def require_non_empty_string(value, label: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise InventoryError(f"{label} must be a non-empty string")
    return value


def require_integer(value, label: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise InventoryError(f"{label} must be an integer")
    return value


def require_string_list(value, label: str) -> list[str]:
    if not isinstance(value, list):
        raise InventoryError(f"{label} must be a list")
    for index, element in enumerate(value):
        if not isinstance(element, str) or not element.strip():
            raise InventoryError(f"{label}[{index}] must be a non-empty string")
    return value


def load_json(path: Path, label: str):
    try:
        text = path.read_text(encoding="utf-8")
    except FileNotFoundError:
        raise InventoryError(f"{label} not found: {path}") from None
    try:
        return json.loads(text)
    except json.JSONDecodeError as exc:
        raise InventoryError(f"invalid JSON in {label} {path}: {exc}") from None


def validate_baseline(baseline) -> tuple[list[str], list[str]]:
    if not isinstance(baseline, dict):
        raise InventoryError("baseline document must be a JSON object")
    schema_version = require_integer(
        baseline.get("schema_version"), "baseline.schema_version"
    )
    if schema_version != 1:
        raise InventoryError("baseline.schema_version must be 1")

    baseline_domains = require_string_list(
        baseline.get("domains"), "baseline.domains"
    )
    if baseline_domains != list(REQUIRED_DOMAINS):
        raise InventoryError(
            "baseline.domains must be exactly: " + ", ".join(REQUIRED_DOMAINS)
        )

    baseline_ids = require_string_list(
        baseline.get("baseline_ids"), "baseline.baseline_ids"
    )
    if not baseline_ids:
        raise InventoryError("baseline.baseline_ids must not be empty")
    seen = set()
    for index, item_id in enumerate(baseline_ids):
        if item_id in seen:
            raise InventoryError(f"duplicate baseline item id at index {index}: {item_id}")
        seen.add(item_id)
    return baseline_domains, baseline_ids


def validate_inventory(data, baseline_ids: list[str]) -> dict:
    if not isinstance(data, dict):
        raise InventoryError("root document must be a JSON object")

    schema_version = require_integer(data.get("schema_version"), "schema_version")
    if schema_version != 1:
        raise InventoryError("schema_version must be 1")

    status_enum = require_string_list(data.get("status_enum"), "status_enum")
    if status_enum != EXPECTED_STATUSES:
        raise InventoryError(
            "status_enum must be exactly: " + ", ".join(EXPECTED_STATUSES)
        )

    accounting = data.get("accounting")
    if not isinstance(accounting, dict):
        raise InventoryError("accounting must be an object")

    denominator = require_string_list(
        accounting.get("denominator_statuses"), "accounting.denominator_statuses"
    )
    if set(denominator) != set(EXPECTED_STATUSES):
        raise InventoryError(
            "accounting.denominator_statuses must contain every status in status_enum"
        )
    if len(denominator) != len(set(denominator)):
        raise InventoryError("accounting.denominator_statuses must not contain duplicates")
    missing_always = [s for s in DENOMINATOR_ALWAYS_INCLUDED if s not in denominator]
    if missing_always:
        raise InventoryError(
            "accounting.denominator_statuses must always include: "
            + ", ".join(missing_always)
        )
    verified_statuses = require_string_list(
        accounting.get("verified_statuses"), "accounting.verified_statuses"
    )
    if verified_statuses != list(VERIFIED_STATUSES):
        raise InventoryError(
            "accounting.verified_statuses must be " + ", ".join(VERIFIED_STATUSES)
        )
    implemented_statuses = require_string_list(
        accounting.get("implemented_statuses"), "accounting.implemented_statuses"
    )
    if implemented_statuses != list(IMPLEMENTED_STATUSES):
        raise InventoryError(
            "accounting.implemented_statuses must be " + ", ".join(IMPLEMENTED_STATUSES)
        )

    domains = data.get("domains")
    if not isinstance(domains, list) or not domains:
        raise InventoryError("domains must be a non-empty list")
    domain_ids = []
    domain_descriptions = {}
    for i, domain in enumerate(domains):
        if not isinstance(domain, dict):
            raise InventoryError(f"domains[{i}] must be an object")
        domain_id = require_non_empty_string(domain.get("id"), f"domains[{i}].id")
        domain_description = require_non_empty_string(
            domain.get("description"), f"domains[{i}].description"
        )
        if domain_id in domain_descriptions:
            raise InventoryError(f"duplicate domain id: {domain_id}")
        domain_descriptions[domain_id] = domain_description
        domain_ids.append(domain_id)

    missing_domains = [d for d in REQUIRED_DOMAINS if d not in domain_descriptions]
    if missing_domains:
        raise InventoryError(
            "missing required domains: " + ", ".join(missing_domains)
        )
    extra_domains = [d for d in domain_ids if d not in REQUIRED_DOMAINS]
    if extra_domains:
        raise InventoryError("unexpected domains: " + ", ".join(extra_domains))
    if set(domain_ids) != set(REQUIRED_DOMAINS):
        raise InventoryError(
            "domains must be exactly the 14 required domain IDs: "
            + ", ".join(REQUIRED_DOMAINS)
        )

    items = data.get("items")
    if not isinstance(items, list) or not items:
        raise InventoryError("items must be a non-empty list")

    seen_ids = set()
    seen_domain_names = set()
    domain_item_counts = {domain_id: 0 for domain_id in domain_ids}

    for i, item in enumerate(items):
        if not isinstance(item, dict):
            raise InventoryError(f"items[{i}] must be an object")
        for field in ("id", "domain", "name", "spec", "status"):
            require_non_empty_string(item.get(field), f"items[{i}].{field}")
        item_id = item["id"]
        if item_id in seen_ids:
            raise InventoryError(f"duplicate item id: {item_id}")
        seen_ids.add(item_id)
        if item["domain"] not in domain_descriptions:
            raise InventoryError(
                f"items[{i}].domain {item['domain']!r} is not declared in domains"
            )
        key = (item["domain"], item["name"].strip().casefold())
        if key in seen_domain_names:
            raise InventoryError(
                f"duplicate item name in domain {item['domain']}: {item['name']}"
            )
        seen_domain_names.add(key)
        if item["status"] not in status_enum:
            raise InventoryError(
                f"items[{i}].status {item['status']!r} is not an allowed status"
            )
        domain_item_counts[item["domain"]] += 1

    empty_domains = [d for d, count in domain_item_counts.items() if count == 0]
    if empty_domains:
        raise InventoryError("domains with no items: " + ", ".join(empty_domains))

    missing_baseline_ids = [item_id for item_id in baseline_ids if item_id not in seen_ids]
    if missing_baseline_ids:
        raise InventoryError(
            "missing baseline item ids: " + ", ".join(missing_baseline_ids)
        )

    for field in ("inventory", "version", "baseline"):
        require_non_empty_string(data.get(field), field)
    require_non_empty_string(accounting.get("rule"), "accounting.rule")

    return {
        "domains": domain_ids,
        "items": items,
        "domain_descriptions": domain_descriptions,
    }


def summarize(validated: dict) -> tuple[list[str], list[dict]]:
    domains = validated["domains"]
    items = validated["items"]

    per_domain = {domain: {status: 0 for status in EXPECTED_STATUSES} for domain in domains}
    for item in items:
        per_domain[item["domain"]][item["status"]] += 1

    rows = []
    for domain in domains:
        counts = per_domain[domain]
        total = sum(counts.values())
        verified = sum(counts[s] for s in VERIFIED_STATUSES)
        implemented = sum(counts[s] for s in IMPLEMENTED_STATUSES)
        rows.append(
            {
                "domain": domain,
                "counts": counts,
                "total": total,
                "verified": verified,
                "implemented": implemented,
                "verified_pct": 100.0 * verified / total,
                "implemented_pct": 100.0 * implemented / total,
            }
        )

    total_counts = {status: sum(row["counts"][status] for row in rows) for status in EXPECTED_STATUSES}
    grand_total = sum(total_counts.values())
    if grand_total != len(items):
        raise InventoryError("internal error: domain totals do not equal item count")
    verified_total = sum(total_counts[s] for s in VERIFIED_STATUSES)
    implemented_total = sum(total_counts[s] for s in IMPLEMENTED_STATUSES)
    rows.append(
        {
            "domain": "TOTAL",
            "counts": total_counts,
            "total": grand_total,
            "verified": verified_total,
            "implemented": implemented_total,
            "verified_pct": 100.0 * verified_total / grand_total,
            "implemented_pct": 100.0 * implemented_total / grand_total,
        }
    )
    return domains, rows


def print_report(rows: list[dict]) -> None:
    print(
        "Accounting: denominator = ALL items in every row; "
        "failed, excluded, blocked_oracle, and not_implemented stay in the denominator."
    )
    print("Coverage columns: verified = verified_analytical + verified_oracle; "
          "implemented = verified + implemented_unverified.")
    print()
    status_headers = {
        "not_implemented": "not_impl",
        "implemented_unverified": "impl_unver",
        "verified_analytical": "ver_analyt",
        "verified_oracle": "ver_oracle",
        "blocked_oracle": "blocked",
        "failed": "failed",
        "excluded": "excluded",
    }
    headers = ["domain", "items"] + [status_headers[s] for s in EXPECTED_STATUSES] + [
        "verified", "verified_%", "implemented", "implemented_%"
    ]
    data_rows = []
    for row in rows:
        data_rows.append(
            [row["domain"], str(row["total"])]
            + [str(row["counts"][s]) for s in EXPECTED_STATUSES]
            + [
                str(row["verified"]),
                f"{row['verified_pct']:.1f}",
                str(row["implemented"]),
                f"{row['implemented_pct']:.1f}",
            ]
        )

    widths = [len(h) for h in headers]
    for values in data_rows:
        for i, value in enumerate(values):
            widths[i] = max(widths[i], len(value))

    def fmt(values):
        return "  ".join(value.rjust(widths[i]) for i, value in enumerate(values))

    print(fmt(headers))
    print("  ".join("-" * w for w in widths))
    for values in data_rows:
        print(fmt(values))

    print()
    total = rows[-1]
    print(
        "TOTAL denominator={denominator} verified={verified} ({verified_pct:.1f}%) "
        "implemented={implemented} ({implemented_pct:.1f}%) "
        "non-verified-in-denominator={non_verified}".format(
            denominator=total["total"],
            verified=total["verified"],
            verified_pct=total["verified_pct"],
            implemented=total["implemented"],
            implemented_pct=total["implemented_pct"],
            non_verified=total["total"] - total["verified"],
        )
    )


def escape_md_cell(value: str) -> str:
    return value.replace("\r", " ").replace("\n", " ").replace("|", "\\|")


def render_markdown(data: dict, validated: dict, rows: list[dict]) -> str:
    version = data["version"]
    rows_by_domain = {row["domain"]: row for row in rows[:-1]}
    total = rows[-1]
    lines = [
        f"# Coverage Inventory {version}",
        "",
        "This is the initial Wave 1D baseline inventory for the Gibiane/Cast3M successor. "
        "Every item starts as `not_implemented` before Wave 1 integration.",
        "",
        "Authoritative machine-readable data: [`coverage-v1.json`](coverage-v1.json). "
        "Accounting rules: [`README.md`](README.md).",
        "",
        "## Accounting",
        "",
        "- Total denominator is always the number of all inventory items, including "
        "`not_implemented`, `failed`, `excluded`, and `blocked_oracle`.",
        "- Verified coverage numerator is `verified_analytical + verified_oracle`.",
        "- Implemented coverage numerator is "
        "`implemented_unverified + verified_analytical + verified_oracle`.",
        "- No status removes an item from the denominator.",
        "",
        "## Summary",
        "",
        "| Domain | Items | "
        + " | ".join(EXPECTED_STATUSES)
        + " | Verified | Verified % | Implemented | Implemented % |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for row in rows[:-1]:
        cells = [
            f"`{row['domain']}`",
            str(row["total"]),
        ] + [str(row["counts"][status]) for status in EXPECTED_STATUSES] + [
            str(row["verified"]),
            f"{row['verified_pct']:.1f}%",
            str(row["implemented"]),
            f"{row['implemented_pct']:.1f}%",
        ]
        lines.append("| " + " | ".join(cells) + " |")
    total_cells = [
        "**TOTAL**",
        f"**{total['total']}**",
    ] + [f"**{total['counts'][status]}**" for status in EXPECTED_STATUSES] + [
        f"**{total['verified']}**",
        f"**{total['verified_pct']:.1f}%**",
        f"**{total['implemented']}**",
        f"**{total['implemented_pct']:.1f}%**",
    ]
    lines.append("| " + " | ".join(total_cells) + " |")
    lines.append("")
    lines.append("## Items by Domain")

    items_by_domain = {domain: [] for domain in validated["domains"]}
    for item in validated["items"]:
        items_by_domain[item["domain"]].append(item)

    for domain in validated["domains"]:
        domain_items = items_by_domain[domain]
        lines.extend(
            [
                "",
                f"### `{domain}` ({len(domain_items)} items)",
                "",
                validated["domain_descriptions"][domain],
                "",
                "| ID | Item | Specification note | Status |",
                "|---|---|---|---|",
            ]
        )
        for item in domain_items:
            lines.append(
                "| `{id}` | `{name}` | {spec} | `{status}` |".format(
                    id=escape_md_cell(item["id"]),
                    name=escape_md_cell(item["name"]),
                    spec=escape_md_cell(item["spec"]),
                    status=escape_md_cell(item["status"]),
                )
            )
    return "\n".join(lines) + "\n"


def check_markdown_sync(path: Path, expected: str) -> None:
    try:
        actual = path.read_text(encoding="utf-8")
    except FileNotFoundError:
        raise InventoryError(
            f"{path.name} not found: {path}; run summarize.py --write-md to generate it"
        ) from None
    if actual == expected:
        return
    first_difference = None
    for line_no, (actual_line, expected_line) in enumerate(
        zip_longest(actual.splitlines(), expected.splitlines()), start=1
    ):
        if actual_line != expected_line:
            first_difference = line_no
            break
    detail = f" (first difference at line {first_difference})" if first_difference else ""
    raise InventoryError(
        f"{path.name} is out of sync with coverage-v1.json{detail}; "
        "run summarize.py --write-md to regenerate it"
    )


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(
        description="Validate and summarize the Gibiane/Cast3M coverage inventory."
    )
    parser.add_argument(
        "inventory",
        nargs="?",
        help="inventory JSON path (default: coverage-v1.json next to this script)",
    )
    md_group = parser.add_mutually_exclusive_group()
    md_group.add_argument(
        "--check-md",
        action="store_true",
        help="require COVERAGE.md to match the rendered inventory",
    )
    md_group.add_argument(
        "--write-md",
        action="store_true",
        help="regenerate COVERAGE.md from the validated inventory",
    )
    args = parser.parse_args(argv[1:])

    path = Path(args.inventory) if args.inventory else DEFAULT_INVENTORY_PATH
    md_path = DEFAULT_COVERAGE_MD_PATH
    check_md = bool(
        args.check_md
        or args.write_md
        or args.inventory is None
        or path.resolve() == DEFAULT_INVENTORY_PATH.resolve()
    )
    try:
        data = load_json(path, "inventory")
        baseline = load_json(DEFAULT_BASELINE_PATH, "baseline")
        _, baseline_ids = validate_baseline(baseline)
        validated = validate_inventory(data, baseline_ids)
        _, rows = summarize(validated)
        rendered_md = render_markdown(data, validated, rows)
        if args.write_md:
            md_path.write_text(rendered_md, encoding="utf-8")
        elif check_md:
            check_markdown_sync(md_path, rendered_md)
    except InventoryError as exc:
        print(f"error: invalid inventory: {exc}", file=sys.stderr)
        return 1

    print_report(rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))

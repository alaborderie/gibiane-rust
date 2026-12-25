#!/usr/bin/env python3
"""Judge `field_references` on a finished campaign; campaign.py ignores them.

The evidence is only read. The campaign is verified first (integrity.load), then
each sample of the Rust and Cast3M sides is compared with the manifest archived
in the journal. Without archived field_references (the 1.0 pilot, whose historical
manifest declares none) the evidence is refused: there is nothing to judge.
Every planned sample stays in the denominator. Exit: 0 all OK, 1 any ECHEC,
2 nothing failed but some BLOQUE or NON_TESTE, 3 evidence refused or --out
not writable. An existing --out, link included, is never replaced.
"""
import argparse
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(REPO / "harness"), str(REPO / "benchmarks")]
import compare  # noqa: E402
import integrity  # noqa: E402
from integrity import BLOQUE, ECHEC, NON_TESTE, OK  # noqa: E402


def judge(cases, samples):
    """{case: {side: {counts, checked, misses}}} from manifest and samples."""
    out = {}
    for case in cases:
        refs = case.get("field_references", {})
        rows = [r for r in samples if r["cas"] == case["id"]]
        entry = out[case["id"]] = {}
        for side in ("cast3m", "rust"):
            counts = dict.fromkeys((OK, ECHEC, BLOQUE, NON_TESTE), 0)
            misses = []
            for row in rows:
                state = row[side]["statut"]
                if state in (OK, ECHEC):
                    got = row[side].get("metriques", {})
                    bad = [n for n, r in refs.items()
                           if n not in got or not compare.within(
                               got[n], r["value"], r["atol"], r["rtol"])]
                    misses += [{"repetition": row["repetition"], "metrique": n,
                                "obtenu": got.get(n),
                                "attendu": refs[n]["value"]} for n in bad]
                    if bad:
                        state = ECHEC
                counts[state] += 1
            entry[side] = {"statuts": counts, "references": len(refs),
                           "ecarts": misses}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("campaign", type=Path)
    ap.add_argument("--out", type=Path, help="new file; never replaced")
    opts = ap.parse_args(argv)
    try:
        campaign = integrity.load(opts.campaign)
    except integrity.Refused as exc:
        print(f"CAMPAGNE REFUSÉE :\n{exc}", file=sys.stderr)
        return 3
    packed = opts.campaign.with_name(integrity.ARCHIVE).read_bytes()
    data = integrity.read_archive(packed)[0].get("journaux/manifeste.json")
    cases = integrity.strict_json(data)["cases"] if data else []
    if not any(c.get("field_references") for c in cases):
        print("CHAMPS REFUSÉS : aucun field_references archivé dans les "
              "journaux, rien à juger", file=sys.stderr)
        return 3
    result = judge(cases, campaign["echantillons"])
    text = json.dumps({"manifeste_sha256": campaign["manifeste_sha256"],
                       "cas": result}, indent=1, ensure_ascii=False) + "\n"
    if opts.out:
        try:
            with open(opts.out, "x", encoding="utf-8") as handle:
                handle.write(text)
        except OSError as exc:
            print(f"ÉCRITURE REFUSÉE : {opts.out} : {exc.strerror}",
                  file=sys.stderr)
            return 3
    for side in ("cast3m", "rust"):
        total = {s: sum(c[side]["statuts"][s] for c in result.values())
                 for s in (OK, ECHEC, BLOQUE, NON_TESTE)}
        print(side, " ".join(f"{s}={n}" for s, n in total.items()))
    seen = {s for c in result.values() for d in c.values()
            for s, n in d["statuts"].items() if n}
    return 1 if ECHEC in seen else 2 if seen & {BLOQUE, NON_TESTE} else 0


if __name__ == "__main__":
    sys.exit(main())

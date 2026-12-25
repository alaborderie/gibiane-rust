#!/usr/bin/env python3
"""Repeated time and memory campaign, on top of harness/compare.py.

Protocol: PROTOCOLE.md (French). Exit status: 0 every planned sample OK,
1 any ECHEC, 2 no failure but some BLOQUE or NON_TESTE, 3 evidence refused and
no report written.
"""
import argparse
import datetime
import json
import os
import platform
import shlex
import shutil
import statistics
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(REPO / "harness"), str(REPO / "benchmarks")]
import compare  # noqa: E402
import integrity  # noqa: E402
from integrity import BLOQUE, ECHEC, NON_TESTE, OK, plan  # noqa: E402

PROTOCOL_VERSION = "1.2"
PROBE = "gnu-time+perf_counter/compare.run_engine"
MIN_REPEATS = 5
MISSED = "référence analytique manquée"
# A side whose figure is this close to an empty program measures the probe.
OVERHEAD_FACTOR = {"wall_time_s": 2.0, "peak_rss_kib": 1.2}
UNITS = {"wall_time_s": "s", "peak_rss_kib": "KiB"}


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def first_line(argv):
    try:
        p = subprocess.run(argv, capture_output=True, text=True, timeout=30)
    except (OSError, subprocess.TimeoutExpired):
        return None
    text = (p.stdout or p.stderr).strip()
    return text.splitlines()[0] if text else None


def read_text(path):
    try:
        return Path(path).read_text().strip()
    except OSError:
        return None


def field_of(path, key):
    for line in (read_text(path) or "").splitlines():
        if line.startswith(key):
            return line.split(":", 1)[1].strip()
    return None


def file_sha(path):
    return compare.sha256(path) if path and Path(path).is_file() else None


def environment():
    root = Path(os.environ.get(
        "GIBIANE_BENCH_ROOT",
        Path.home() / ".local/share/gibiane-benchmark"))
    oracle = read_text(root / "oracle-manifest.json")
    return {
        "systeme": platform.platform(),
        "machine": platform.machine(),
        "processeur": field_of("/proc/cpuinfo", "model name"),
        "coeurs_logiques": os.cpu_count(),
        "memoire_totale": field_of("/proc/meminfo", "MemTotal"),
        "gouverneur": read_text(
            "/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor"),
        "variables": {k: os.environ[k] for k in sorted(os.environ)
                      if k in ("LANG", "LC_ALL", "OMP_NUM_THREADS",
                               "RAYON_NUM_THREADS")},
        "python": platform.python_version(),
        "rustc": first_line(["rustc", "--version"]),
        "cargo": first_line(["cargo", "--version"]),
        "gnu_time": first_line([compare.GNU_TIME, "--version"]),
        "git": compare.git_state(),
        "oracle_manifest": json.loads(oracle) if oracle else None,
        "empreintes": {
            "gnu_time": file_sha(compare.GNU_TIME),
            **{path: file_sha(REPO / path) for path in integrity.TOOLS},
        },
    }


def overhead_probe(out_dir, timeout):
    """The same probe around an empty program: what the boundary itself costs."""
    _, _, code, timed_out, sample = compare.measure(
        [shutil.which("true")], out_dir, timeout,
        out_dir.resolve() / "vide.time")
    return {**sample, "ok": code == 0 and not timed_out}


def timed_side(case, argv, path, out_dir, name, timeout):
    """One run through the common probe, judged by the harness."""
    load = os.getloadavg()[0]
    started = now()
    run = compare.run_engine(argv, path, case["sha256"], out_dir, name,
                             timeout)
    ok = compare.satisfies(case, run)
    reason = run["reason"] or ("" if ok else MISSED)
    return {
        "statut": OK if ok else ECHEC, "raison": reason,
        "debut_utc": started, "charge_1min": load,
        "wall_time_s": run.get("wall_time_s"),
        "peak_rss_kib": run.get("peak_rss_kib"),
        "exit_code": run.get("exit_code"),
        "metriques": run["metrics"], "commande": run.get("command"),
        "stdout_sha256": file_sha(out_dir / f"{name}.stdout.log"),
        "stderr_sha256": file_sha(out_dir / f"{name}.stderr.log"),
    }


def oracle_check(case, path, out_dir, timeout):
    """Ask the trusted runner. Its own timing is never used for a ratio."""
    run, _ = compare.run_once(
        "oracle", [str(compare.TRUSTED_RUNNER)], case, path, out_dir, timeout,
        1)
    ok = (compare.satisfies(case, run)
          and run.get("oracle_verified") is True)
    status = OK if ok else BLOQUE if run.get("blocked") else ECHEC
    launcher = None
    if ok:
        result = json.loads(
            (out_dir / "oracle_run" / "result.json").read_text())
        launcher = result["launcher"]
    return {
        "statut": status,
        "raison": "" if ok else run["reason"] or MISSED,
        "exit_code": run.get("runner_exit_code"), "lanceur": launcher,
        "version": run.get("oracle_version"),
        "metriques": run.get("metrics", {}),
    }


def not_tested(reason):
    return {"statut": NON_TESTE, "raison": reason}


def run_sample(sample, case, corpus, engine, out_dir, timeout):
    path = (corpus / case["path"]).resolve()
    out_dir.mkdir(parents=True)
    bad = compare.input_problem(path, case["sha256"])
    if case.get("expected_error"):
        bad = "cas négatif, hors campagne de performance"
    if bad:
        for side in ("oracle", "cast3m", "rust"):
            sample[side] = not_tested(bad)
        return
    sample["temoin_vide"] = overhead_probe(out_dir, timeout)
    # The oracle verdict always comes before any Rust process.
    sample["oracle"] = verdict = oracle_check(case, path, out_dir, timeout)
    sample["ordre"] = integrity.run_order(sample["repetition"])
    for side in sample["ordre"]:
        if side == "rust":
            if engine is None:
                sample[side] = not_tested("moteur Rust introuvable")
            else:
                sample[side] = timed_side(case, engine, path, out_dir, side,
                                          timeout)
        elif verdict["statut"] == OK:
            sample[side] = timed_side(case, [verdict["lanceur"]], path,
                                      out_dir, side, timeout)
        else:
            sample[side] = {"statut": verdict["statut"],
                            "raison": "pas d'oracle vérifié : non mesuré"}


def summary(values):
    if not values:
        return None
    return {"n": len(values), "mediane": statistics.median(values),
            "min": min(values), "max": max(values)}


def refusals(campaign, case, rows, metric):
    """Why no Rust/Cast3M ratio may be published; empty when one may."""
    why = []
    measured = [r for r in rows if not r["echauffement"]]
    if campaign["nature"] != "mesure":
        why.append("données synthétiques")
    if campaign["sonde"] != PROBE:
        why.append("sonde de mesure différente de celle du protocole")
    if len(measured) < MIN_REPEATS:
        why.append(f"moins de {MIN_REPEATS} répétitions mesurées")
    for side, label in (("oracle", "vérification oracle"),
                        ("cast3m", "Cast3M mesuré"), ("rust", "Rust")):
        bad = [r[side]["statut"] for r in rows if r[side]["statut"] != OK]
        if bad:
            counts = ", ".join(f"{s}×{bad.count(s)}" for s in sorted(set(bad)))
            why.append(f"{label} : {counts}")
    if why:
        return why
    if campaign["protocole"] != PROTOCOL_VERSION:
        why.append(f"protocole antérieur à {PROTOCOL_VERSION}")
    if campaign["environnement"]["git"]["dirty"]:
        why.append("arbre modifié, outils de mesure non identifiés")
    if not case["references"]:
        why.append("aucune référence pour comparer les résultats")
    if why:
        return why
    for r in rows:
        for name, ref in case["references"].items():
            left = r["rust"]["metriques"].get(name)
            right = r["cast3m"]["metriques"].get(name)
            if left is None or right is None or not compare.within(
                    left, right, ref["atol"], ref["rtol"]):
                why.append(f"résultats Rust et Cast3M divergents sur {name}")
                return why
    nulls = [r["temoin_vide"][metric] for r in measured
             if r["temoin_vide"] and r["temoin_vide"]["ok"]]
    if len(nulls) != len(measured) or None in nulls:
        return ["témoin vide incomplet"]
    floor = statistics.median(nulls) * OVERHEAD_FACTOR[metric]
    for side in ("cast3m", "rust"):
        values = [r[side][metric] for r in measured]
        if None in values:
            why.append(f"{metric} absent côté {side}")
        elif statistics.median(values) < floor:
            why.append(f"{side} dominé par le surcoût de la sonde "
                       f"(médiane sous {OVERHEAD_FACTOR[metric]} × témoin vide)")
    cores = campaign["environnement"]["coeurs_logiques"]
    if metric == "wall_time_s" and any(
            r[side]["charge_1min"] > cores
            for r in measured for side in ("cast3m", "rust")):
        why.append("machine saturée (charge à 1 min > cœurs logiques)")
    return why


def analyse(campaign):
    """Statistics and ratios, recomputed from the raw series alone."""
    problems = integrity.coherence(campaign)
    if problems:
        raise integrity.Refused(problems)
    results = []
    for case in campaign["cas"]:
        rows = [r for r in campaign["echantillons"] if r["cas"] == case["id"]]
        entry = {"cas": case["id"], "statuts": {}, "mesures": {}}
        for side in ("oracle", "cast3m", "rust"):
            entry["statuts"][side] = {
                s: sum(r[side]["statut"] == s for r in rows)
                for s in (OK, ECHEC, BLOQUE, NON_TESTE)}
        for metric in UNITS:
            data = {"unite": UNITS[metric]}
            for side in ("temoin_vide", "cast3m", "rust"):
                data[side] = summary([
                    r[side][metric] for r in rows
                    if not r["echauffement"] and r[side]
                    and r[side].get(metric) is not None
                    and r[side].get("statut", OK) == OK])
            data["refus"] = refusals(campaign, case, rows, metric)
            data["ratio_rust_sur_cast3m"] = None if data["refus"] else (
                data["rust"]["mediane"] / data["cast3m"]["mediane"])
            entry["mesures"][metric] = data
        results.append(entry)
    return results


def exit_status(campaign):
    seen = {r[side]["statut"] for r in campaign["echantillons"]
            for side in ("oracle", "cast3m", "rust")}
    if ECHEC in seen:
        return 1
    return 2 if seen & {BLOQUE, NON_TESTE} else 0


def show(stats, metric):
    if not stats:
        return "—"
    fmt = "{:.4f}" if metric == "wall_time_s" else "{:.0f}"
    return (f"{fmt.format(stats['mediane'])} [{fmt.format(stats['min'])} ; "
            f"{fmt.format(stats['max'])}] (n={stats['n']})")


def report(campaign):
    env = campaign["environnement"]
    loads = [r[s]["charge_1min"] for r in campaign["echantillons"]
             for s in ("cast3m", "rust") if "charge_1min" in r[s]]
    lines = [
        "# Rapport de campagne" + (
            " (DONNÉES SYNTHÉTIQUES)" if campaign["nature"] != "mesure"
            else ""),
        "",
        f"Protocole {campaign['protocole']}. Début {campaign['debut_utc']}, "
        f"fin {campaign['fin_utc']}. Commit `{env['git']['commit']}`"
        f"{' (arbre modifié)' if env['git']['dirty'] else ''}.",
        f"Moteur Rust : `{campaign['moteur']['version']}`, SHA256 "
        f"`{campaign['moteur']['sha256']}`.",
        f"Corpus {campaign['corpus_version']}, manifeste "
        f"`{campaign['manifeste_sha256']}`.",
        f"{env['processeur']}, {env['coeurs_logiques']} cœurs logiques, "
        f"gouverneur {env['gouverneur']}."
        + (f" Charge à 1 min pendant les mesures : {min(loads):.2f} à "
           f"{max(loads):.2f}." if loads else ""),
        f"{campaign['echauffements']} échauffement(s) exclus, "
        f"{campaign['repetitions']} répétitions mesurées par cas. "
        "Format : médiane [min ; max] sur les échantillons OK.",
        "",
        "## Statuts (échauffements compris)",
        "",
        "| Cas | Côté | OK | ECHEC | BLOQUE | NON_TESTE |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    results = analyse(campaign)
    for entry in results:
        for side, counts in entry["statuts"].items():
            lines.append(f"| {entry['cas']} | {side} | " + " | ".join(
                str(counts[s]) for s in (OK, ECHEC, BLOQUE, NON_TESTE)) + " |")
    lines += ["", "## Séries résumées", "",
              "| Cas | Mesure | Témoin vide | Rust | Cast3M | "
              "Ratio Rust/Cast3M |",
              "| --- | --- | --- | --- | --- | --- |"]
    for entry in results:
        for metric, data in entry["mesures"].items():
            ratio = data["ratio_rust_sur_cast3m"]
            lines.append(
                f"| {entry['cas']} | {metric} ({data['unite']}) | "
                + " | ".join(show(data[s], metric)
                             for s in ("temoin_vide", "rust", "cast3m"))
                + f" | {'REFUSÉ' if ratio is None else f'{ratio:.3f}'} |")
    lines += ["", "## Causes de refus", ""]
    for entry in results:
        for metric, data in entry["mesures"].items():
            if data["refus"]:
                lines.append(f"- {entry['cas']}, {metric} : "
                             + " ; ".join(data["refus"]) + ".")
    reasons = sorted({r["oracle"]["raison"] for r in campaign["echantillons"]
                      if r["oracle"]["statut"] != OK})
    if reasons:
        lines += ["", "## Motifs de l'oracle", ""] + [f"- {x}" for x in reasons]
    return "\n".join(lines) + "\n"


def write_campaign(out, campaign):
    (out / "campaign.json").write_text(
        json.dumps(campaign, indent=1, ensure_ascii=False) + "\n")


def write_report(campaign_path, target):
    """Verify first; never replace an existing file."""
    text = report(integrity.load(campaign_path))
    with open(target, "x", encoding="utf-8") as handle:
        handle.write(text)


def run(opts):
    manifest_path = opts.manifest.resolve()
    manifest = json.loads(manifest_path.read_text())
    cases = manifest["cases"]
    out = opts.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        sys.exit(f"dossier de sortie non vide : {out}")
    engine = compare.resolve_cmd(opts.engine_cmd)
    program = engine[0] if engine else None
    if not compare.has_gnu_time():
        sys.exit("GNU /usr/bin/time requis : aucune sonde sans lui")
    campaign = {
        "protocole": PROTOCOL_VERSION,
        "nature": "synthetique" if opts.synthetic else "mesure",
        "sonde": PROBE, "debut_utc": now(), "fin_utc": None,
        "echauffements": opts.warmups, "repetitions": opts.repeats,
        "delai_s": opts.timeout,
        "arguments": shlex.join(sys.argv),
        "environnement": environment(),
        "charge_debut": os.getloadavg(),
        "charge_fin": None,
        "corpus_version": manifest["corpus_version"],
        "manifeste_sha256": compare.sha256(manifest_path),
        "moteur": {"commande": engine, "sha256": file_sha(program),
                   "version": None},
        "cas": integrity.case_records(manifest),
        "echantillons": plan(cases, opts.warmups, opts.repeats),
    }
    write_campaign(out, campaign)
    logs = out / "journaux"
    by_id = {c["id"]: c for c in cases}
    for sample in campaign["echantillons"]:
        run_sample(sample, by_id[sample["cas"]], manifest_path.parent, engine,
                   logs / sample["cas"] / f"r{sample['repetition']:02}",
                   opts.timeout)
        write_campaign(out, campaign)
    if engine:
        campaign["moteur"]["version"] = compare.version_of(engine)
    campaign.update(fin_utc=now(), charge_fin=os.getloadavg())
    write_campaign(out, campaign)
    shutil.copyfile(out / "campaign.json", logs / "campaign.json")
    shutil.copyfile(manifest_path, logs / "manifeste.json")
    with tarfile.open(out / integrity.ARCHIVE, "w:xz") as archive:
        archive.add(logs, arcname="journaux")
    campaign["journaux_sha256"] = file_sha(out / integrity.ARCHIVE)
    write_campaign(out, campaign)
    write_report(out / "campaign.json", out / "RAPPORT.md")
    return campaign


def main(args=None):
    try:
        return command(args)
    except integrity.Refused as exc:
        print(f"RAPPORT REFUSÉ, aucun ratio :\n{exc}", file=sys.stderr)
        return 3


def command(args):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="command", required=True)
    go = sub.add_parser("mesurer")
    go.add_argument("--manifest", type=Path,
                    default=REPO / "corpus/v1/manifest.json")
    go.add_argument("--engine-cmd",
                    default=str(REPO / "target/release/gibiane"))
    go.add_argument("--out", type=Path, default=None)
    go.add_argument("--repeats", type=int, default=MIN_REPEATS)
    go.add_argument("--warmups", type=int, default=1)
    go.add_argument("--timeout", type=float, default=300)
    go.add_argument("--synthetic", action="store_true",
                    help="mark the data as synthetic: no ratio, ever")
    again = sub.add_parser("rapport", help="rebuild the report from raw data")
    again.add_argument("campaign", type=Path)
    again.add_argument("--out", type=Path, default=None,
                       help="write a new file; an existing one is kept")
    opts = ap.parse_args(args)
    if opts.command == "rapport":
        if opts.out is None:
            sys.stdout.write(report(integrity.load(opts.campaign)))
            return 0
        try:
            write_report(opts.campaign, opts.out)
        except FileExistsError:
            print(f"fichier existant conservé : {opts.out}", file=sys.stderr)
            return 3
        return 0
    if opts.repeats < MIN_REPEATS:
        ap.error(f"--repeats must be at least {MIN_REPEATS}")
    if opts.warmups < integrity.MIN_WARMUPS:
        ap.error(f"--warmups must be at least {integrity.MIN_WARMUPS}")
    if opts.out is None:
        (REPO / "target/benchmarks").mkdir(parents=True, exist_ok=True)
        opts.out = Path(tempfile.mkdtemp(dir=REPO / "target/benchmarks"))
    campaign = run(opts)
    print(f"evidence: {opts.out}")
    return exit_status(campaign)


if __name__ == "__main__":
    sys.exit(main())

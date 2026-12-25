"""Decide whether a campaign file and its journal can be trusted.

`coherence` needs the campaign alone; `load` also reads the journal archive
and git. Neither changes a file. PROTOCOLE.md, "Vérification des preuves".
"""
import datetime
import hashlib
import io
import json
import lzma
import math
import re
import subprocess
import sys
import tarfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "harness"))
import compare  # noqa: E402

OK, ECHEC, BLOQUE, NON_TESTE = "OK", "ECHEC", "BLOQUE", "NON_TESTE"
MIN_WARMUPS = 1
SIDES = ("oracle", "cast3m", "rust")
ARCHIVE = "journaux.tar.xz"
# Everything in this repository that takes part in a measurement or a report.
TOOLS = ("harness/compare.py", "harness/parse_output.py",
         "scripts/run_cast3m_oracle.sh", "scripts/install_cast3m.sh",
         "benchmarks/campaign.py", "benchmarks/integrity.py",
         "benchmarks/PROTOCOLE.md")
# Protocol 1.0 journals hold no wall time, so nothing can vouch for an edited
# 1.0 file. Only the published pilot is accepted, by digest.
HISTORICAL = {
    "e165316d79cd2f2329dfe2372a4da23f4705b06cf7c5eb4834802c613823f716":
        "6b54aa68567da8070574c189da27f66d708defa644867731e24f72fe2199d2e6"}
# Clock drift allowed between perf_counter and the UTC start times.
CLOCK_SLACK = 1e-3


class Refused(Exception):
    """The evidence is missing, altered or contradictory: no report."""

    def __init__(self, problems):
        super().__init__("\n".join(f"- {p}" for p in problems))
        self.problems = problems


def plan(cases, warmups, repeats):
    """Every sample that must exist, NON_TESTE until it is run."""
    pending = {"statut": NON_TESTE,
               "raison": "campagne interrompue avant cet échantillon"}
    return [
        {"cas": case["id"], "repetition": i + 1,
         "echauffement": i < warmups, "temoin_vide": None,
         **{side: dict(pending) for side in SIDES}}
        for i in range(warmups + repeats) for case in cases]


def run_order(repetition):
    order = ["cast3m", "rust"]
    return order if repetition % 2 else order[::-1]


def case_records(manifest):
    return [{k: c.get(k) for k in ("id", "sha256", "references")}
            for c in manifest["cases"]]


def number(x):
    try:
        return type(x) in (int, float) and math.isfinite(x)
    except OverflowError:
        return False


def positive(x):
    return number(x) and x > 0


def natural(x):
    return type(x) is int and x >= 0


def text(x):
    return isinstance(x, str) and x != ""


def digest(x):
    return isinstance(x, str) and bool(re.fullmatch("[0-9a-f]{64}", x))


def commit_id(x):
    return isinstance(x, str) and bool(re.fullmatch("[0-9a-f]{40,64}", x))


def instant(x):
    try:
        return datetime.datetime.fromisoformat(x).tzinfo is not None
    except (TypeError, ValueError):
        return False


def optional(shape):
    return lambda x: x is None or shape(x)


def one_of(*values):
    return lambda x: any(type(x) is type(v) and x == v for v in values)


def command(x):
    return isinstance(x, list) and x != [] and all(map(text, x))


def metrics(x):
    return isinstance(x, dict) and all(map(number, x.values()))


def references(x):
    return isinstance(x, dict) and all(
        isinstance(r, dict) and all(number(r.get(k)) for k in
                                    ("value", "atol", "rtol"))
        for r in x.values())


CAMPAIGN = {
    "protocole": one_of("1.0", "1.1", "1.2"),
    "nature": one_of("mesure", "synthetique"),
    "sonde": text, "debut_utc": instant, "fin_utc": instant,
    "echauffements": lambda x: natural(x) and x >= MIN_WARMUPS,
    "repetitions": natural,
    "environnement": {
        "coeurs_logiques": lambda x: natural(x) and x > 0,
        "processeur": optional(text), "gouverneur": optional(text),
        "oracle_manifest": lambda x: x is None or isinstance(x, dict),
        "git": {"commit": commit_id, "dirty": one_of(True, False)},
        "empreintes": lambda x: isinstance(x, dict) and x != {}
        and all(map(digest, x.values()))},
    "corpus_version": text, "manifeste_sha256": digest,
    "moteur": {"commande": optional(command), "sha256": optional(digest),
               "version": optional(text)},
    "cas": [{"id": text, "sha256": digest,
             "references": optional(references)}],
    "echantillons": [{
        "cas": text, "repetition": natural, "echauffement": one_of(True, False),
        "temoin_vide": lambda x: x is None or isinstance(x, dict),
        **{side: {"statut": one_of(OK, ECHEC, BLOQUE, NON_TESTE),
                  "raison": lambda x: isinstance(x, str)} for side in SIDES}}],
}
NULL_PROBE = {"ok": one_of(True, False), "wall_time_s": positive,
              "peak_rss_kib": optional(positive)}
TIMED = {"debut_utc": instant, "charge_1min": lambda x: number(x) and x >= 0,
         "metriques": metrics}
# What a clean run must have, and what a failed one may lack.
MEASURED = {"wall_time_s": positive,
            "peak_rss_kib": lambda x: natural(x) and x > 0,
            "exit_code": one_of(0), "commande": command,
            "stdout_sha256": digest, "stderr_sha256": digest}
SIDE_SHAPE = {
    OK: {**TIMED, **MEASURED},
    ECHEC: {**TIMED, **MEASURED, "exit_code": lambda x: type(x) is int}}
SIDE_SHAPE[ECHEC] = {
    **TIMED, **{k: optional(SIDE_SHAPE[ECHEC][k]) for k in MEASURED}}
ORACLE_SHAPE = {
    OK: {"exit_code": one_of(0), "lanceur": text, "version": text,
         "metriques": metrics},
    BLOQUE: {"exit_code": one_of(0, 77), "lanceur": one_of(None)},
    ECHEC: {"lanceur": one_of(None), "metriques": metrics}}


def misfits(value, shape, where):
    """Every place where `value` does not have the shape."""
    if callable(shape):
        return [] if shape(value) else [f"{where} : valeur invalide {value!r}"]
    if isinstance(shape, list):
        if not isinstance(value, list) or not value:
            return [f"{where} : liste attendue"]
        return [m for i, item in enumerate(value)
                for m in misfits(item, shape[0], f"{where}[{i}]")]
    if not isinstance(value, dict):
        return [f"{where} : objet attendu"]
    return [m for key, sub in shape.items() for m in (
        misfits(value[key], sub, f"{where}.{key}") if key in value
        else [f"{where}.{key} : absent"])]


def label(row):
    return f"{row['cas']} répétition {row['repetition']}"


def row_problems(campaign, case, row):
    """Contradictions between the statuses and figures of one sample."""
    where = label(row)
    state = {side: row[side]["statut"] for side in SIDES}
    bad = [f"{where}, {side} : {state[side]} sans raison" for side in SIDES
           if state[side] != OK and not row[side]["raison"]]
    # A side that never ran records why, and nothing a run would have produced.
    for side in ("cast3m", "rust"):
        ran = state[side] in SIDE_SHAPE and (
            side == "rust" or state["oracle"] == OK)
        extra = sorted(set(row[side]) - {"statut", "raison"})
        if extra and not ran:
            bad.append(f"{where}, {side} : champs d'exécution sans exécution "
                       f"({', '.join(extra)})")
    if state["oracle"] == NON_TESTE:
        if set(state.values()) != {NON_TESTE} \
                or row["temoin_vide"] is not None or "ordre" in row:
            bad.append(f"{where} : mesuré alors que l'oracle n'a pas été "
                       "interrogé")
        return bad
    bad += misfits(row["temoin_vide"], NULL_PROBE, f"{where}, temoin_vide")
    if not bad and row["temoin_vide"]["ok"] \
            and row["temoin_vide"]["peak_rss_kib"] is None:
        bad.append(f"{where}, temoin_vide.peak_rss_kib : absent")
    if row.get("ordre") != run_order(row["repetition"]):
        bad.append(f"{where} : ordre des mesures absent ou hors protocole")
    bad += misfits(row["oracle"], ORACLE_SHAPE[state["oracle"]],
                   f"{where}, oracle")
    engine = campaign["moteur"]["commande"]
    if (state["rust"] == NON_TESTE) != (engine is None) \
            or state["rust"] == BLOQUE:
        bad.append(f"{where} : statut Rust {state['rust']} incompatible avec "
                   "le moteur enregistré")
    if state["oracle"] == OK:
        if state["cast3m"] not in (OK, ECHEC):
            bad.append(f"{where} : oracle OK mais Cast3M {state['cast3m']}")
    elif state["cast3m"] != state["oracle"]:
        bad.append(f"{where} : Cast3M mesuré sans oracle vérifié")
    for side in ("cast3m", "rust"):
        # An unverified oracle leaves an ECHEC here without any run.
        if state[side] in SIDE_SHAPE and not (
                side == "cast3m" and state["oracle"] != OK):
            bad += misfits(row[side], SIDE_SHAPE[state[side]],
                           f"{where}, {side}")
    if bad:
        return bad
    for side in SIDES:
        if state[side] == OK and not compare.satisfies(
                {"references": case["references"] or {}},
                {"ok": True, "metrics": row[side]["metriques"]}):
            bad.append(f"{where}, {side} : OK sans ses références analytiques")
    if state["oracle"] == OK:
        manifest = campaign["environnement"]["oracle_manifest"] or {}
        if manifest.get("status") != "VERIFIED":
            bad.append(f"{where} : oracle OK alors que son manifeste est "
                       f"{manifest.get('status', 'absent')}")
        elif (row["oracle"]["lanceur"], row["oracle"]["version"]) != (
                manifest.get("launcher_path"), manifest.get("version")):
            bad.append(f"{where} : lanceur ou version hors manifeste oracle")
    for side, program in (("cast3m", row["oracle"].get("lanceur")),
                          ("rust", engine and engine[0])):
        ran = row[side].get("commande")
        if ran and ran[0] != program:
            bad.append(f"{where}, {side} : programme {ran[0]} inattendu")
    return bad


def coherence(campaign):
    """Every contradiction inside the campaign; empty when there is none."""
    bad = misfits(campaign, CAMPAIGN, "campagne")
    if bad:
        return bad
    cases = {c["id"]: c for c in campaign["cas"]}
    if len(cases) != len(campaign["cas"]):
        return ["campagne.cas : identifiant en double"]
    keys = ("cas", "repetition", "echauffement")
    rows = campaign["echantillons"]
    # Compare sizes first: a forged repetition count must not build a plan.
    expected = len(cases) * (campaign["echauffements"]
                             + campaign["repetitions"])
    if len(rows) != expected or [[r[k] for k in keys] for r in rows] != [
            [r[k] for k in keys] for r in plan(
                campaign["cas"], campaign["echauffements"],
                campaign["repetitions"])]:
        return [f"plan non respecté : {len(rows)} échantillons pour {expected} "
                "prévus, ou répétition ou échauffement manquant, dupliqué ou "
                "déplacé"]
    if campaign["moteur"]["commande"] and not campaign["moteur"]["sha256"]:
        bad.append("campagne.moteur.sha256 : absent")
    for row in rows:
        bad += row_problems(campaign, cases[row["cas"]], row)
    return bad or timeline_problems(campaign)


def timeline_problems(campaign):
    """Runs are sequential: each starts after the previous one has ended."""
    free = datetime.datetime.fromisoformat(campaign["debut_utc"]).timestamp()
    for row in campaign["echantillons"]:
        for side in row.get("ordre", ()):
            run = row[side]
            if "debut_utc" not in run:
                continue
            start = datetime.datetime.fromisoformat(
                run["debut_utc"]).timestamp()
            if start < free:
                return [f"{label(row)}, {side} : début ou durée incompatible "
                        "avec la mesure précédente"]
            wall = run["wall_time_s"] or 0
            free = start + wall - CLOCK_SLACK * (1 + wall)
    end = datetime.datetime.fromisoformat(campaign["fin_utc"]).timestamp()
    return ["campagne.fin_utc : antérieure à la dernière mesure"] \
        if end < free else []


def strict_json(data):
    def constant(name):
        raise ValueError(f"constante non finie {name}")

    def unique(pairs):
        if len(dict(pairs)) != len(pairs):
            raise ValueError("clé JSON en double")
        return dict(pairs)

    return json.loads(data, parse_constant=constant, object_pairs_hook=unique)


def read_archive(data):
    """{name: bytes} of the regular files and the set of directories."""
    files, folders = {}, set()
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:xz") as archive:
        for member in archive:
            if member.name in files or member.name in folders \
                    or not (member.isfile() or member.isdir()):
                raise ValueError(f"entrée d'archive inattendue {member.name}")
            if member.isdir():
                folders.add(member.name)
            else:
                files[member.name] = archive.extractfile(member).read()
    return files, folders


def sha(data):
    return None if data is None else hashlib.sha256(data).hexdigest()


def committed(commit, path):
    """The bytes of a file at the recorded commit, or None."""
    p = subprocess.run(["git", "-C", str(REPO), "cat-file", "blob",
                        f"{commit}:{path}"], capture_output=True)
    return p.stdout if p.returncode == 0 else None


def rss_problems(where, recorded, time_file):
    lines = (time_file or b"").split()
    if recorded is not None and lines[-1:] != [str(recorded).encode()]:
        return [f"{where} : mémoire différente du relevé GNU time"]
    return []


def side_problems(where, run, files, stem):
    """One timed run against its own listing and GNU time record."""
    out, err = (files.get(f"{stem}.{s}.log") for s in ("stdout", "stderr"))
    if (sha(out), sha(err)) != (run["stdout_sha256"], run["stderr_sha256"]):
        return [f"{where} : journal absent ou d'empreinte différente"]
    bad = rss_problems(where, run["peak_rss_kib"], files.get(f"{stem}.time"))
    if out is not None:
        parsed, reasons = compare.read_listing(out, err)
        if parsed["metrics"] != run["metriques"]:
            bad.append(f"{where} : métriques différentes du journal")
        if run["statut"] == OK and (
                reasons or len(files.get(f"{stem}.time", b"").splitlines()) != 1):
            bad.append(f"{where} : OK contredit par le journal")
    return bad


def oracle_problems(where, case, oracle, files, stem):
    """The recorded verdict against what the trusted runner printed."""
    printed = files.get(f"{stem}/oracle.runner.stdout.log")
    status = oracle["statut"]
    try:
        result = strict_json(printed)
        state = result["status"]
    except (TypeError, ValueError, KeyError):
        # A runner that broke down leaves no verdict: only ECHEC fits.
        return [] if status == ECHEC else [
            f"{where} : verdict du runner absent ou illisible"]
    if status == ECHEC:
        return [f"{where} : ECHEC alors que le runner est bloqué"] \
            if state == "blocked" else []
    saved = files.get(f"{stem}/oracle_run/result.json")
    try:
        same = strict_json(saved) == result
    except (TypeError, ValueError):
        same = False
    if not same:
        return [f"{where} : result.json absent ou différent du runner"]
    if oracle["exit_code"] == 77:
        fits = (state == "blocked" and result.get("oracle_verified") is False
                and result.get("reason") == oracle["raison"])
        return [] if fits else [
            f"{where} : blocage contredit par le journal du runner"]
    bad = []
    if state != "ok" or result.get("exit_code") != 0 \
            or result.get("business_error") is not False \
            or result.get("oracle_verified") is not (status == OK):
        bad.append(f"{where} : {status} contredit par le journal du runner")
    if result.get("input_sha256") != case["sha256"]:
        bad.append(f"{where} : l'oracle a reçu un autre fichier")
    if status == OK:
        if (result.get("launcher"), result.get("oracle_version")) != (
                oracle["lanceur"], oracle["version"]):
            bad.append(f"{where} : lanceur ou version contredits par le runner")
        streams = [files.get(f"{stem}/oracle_run/{s}.log")
                   for s in ("stdout", "stderr")]
        if None in streams:
            bad.append(f"{where} : listing de l'oracle absent")
        else:
            parsed, reasons = compare.read_listing(*streams)
            if reasons or parsed["metrics"] != oracle["metriques"]:
                bad.append(f"{where} : métriques différentes du listing")
    return bad


def manifest_problems(campaign, files):
    """The cases and tolerances against the corpus manifest itself."""
    data = files.get("journaux/manifeste.json")
    if data is None:
        data = committed(campaign["environnement"]["git"]["commit"],
                         f"corpus/{campaign['corpus_version']}/manifest.json")
    if sha(data) != campaign["manifeste_sha256"]:
        return ["manifeste du corpus absent ou d'empreinte différente"]
    manifest = strict_json(data)
    if case_records(manifest) != campaign["cas"] \
            or manifest["corpus_version"] != campaign["corpus_version"]:
        return ["cas ou références différents du manifeste du corpus"]
    names = {c["id"]: Path(c["path"]).name for c in manifest["cases"]}
    return [
        f"{label(row)}, {side} : fichier d'entrée inattendu"
        for row in campaign["echantillons"] for side in ("cast3m", "rust")
        if row[side].get("commande") and not any(
            Path(a).name == names[row["cas"]] for a in row[side]["commande"])]


def tool_problems(environment):
    """The recorded digests of our tools against the recorded commit.

    A dirty tree cannot be checked; it refuses the ratio instead.
    """
    recorded = environment["empreintes"]
    if environment["git"]["dirty"]:
        return []
    return [f"empreinte de {path} différente du commit enregistré"
            for path in recorded if path != "gnu_time" and sha(committed(
                environment["git"]["commit"], path)) != recorded[path]]


def journal_problems(campaign, files, folders):
    bad = []
    stems = {f"journaux/{r['cas']}/r{r['repetition']:02}"
             for r in campaign["echantillons"]}
    if {f for f in folders if f.count("/") == 2} != stems:
        bad.append("journaux : échantillons différents du plan")
    cases = {c["id"]: c for c in campaign["cas"]}
    for row in campaign["echantillons"]:
        if row["temoin_vide"] is None:
            continue
        stem = f"journaux/{row['cas']}/r{row['repetition']:02}"
        case, where = cases[row["cas"]], label(row)
        bad += rss_problems(f"{where}, temoin_vide",
                            row["temoin_vide"]["peak_rss_kib"],
                            files.get(f"{stem}/vide.time"))
        bad += oracle_problems(f"{where}, oracle", case, row["oracle"], files,
                               stem)
        for side in ("cast3m", "rust"):
            if "debut_utc" in row[side]:
                bad += side_problems(f"{where}, {side}", row[side], files,
                                     f"{stem}/{side}")
    return bad


def load(path):
    """The campaign at `path`, or Refused with every reason found."""
    path = Path(path)
    try:
        raw = path.read_bytes()
        campaign = strict_json(raw)
    except (OSError, ValueError, RecursionError) as exc:
        raise Refused([f"campagne illisible : {exc}"]) from exc
    bad = coherence(campaign)
    if bad:
        raise Refused(bad)
    try:
        packed = path.with_name(ARCHIVE).read_bytes()
        files, folders = read_archive(packed)
    except (OSError, ValueError, EOFError, tarfile.TarError,
            lzma.LZMAError) as exc:
        raise Refused([f"journaux absents ou illisibles : {exc}"]) from exc
    if campaign["protocole"] == "1.0":
        if HISTORICAL.get(sha(raw)) != sha(packed):
            bad.append("protocole 1.0 : temps non journalisés, seul le pilote "
                       "historique intact est accepté")
    else:
        if campaign.get("journaux_sha256") != sha(packed):
            bad.append("empreinte de l'archive des journaux absente ou "
                       "différente")
        copy = files.get("journaux/campaign.json")
        try:
            same = strict_json(copy) == {
                k: v for k, v in campaign.items() if k != "journaux_sha256"}
        except (TypeError, ValueError):
            same = False
        if not same:
            bad.append("campagne différente de sa copie journalisée")
        missing = {"gnu_time", *TOOLS} - set(
            campaign["environnement"]["empreintes"])
        bad += [f"empreinte de {p} absente" for p in sorted(missing)]
    try:
        bad += manifest_problems(campaign, files)
    except (KeyError, TypeError, ValueError) as exc:
        bad.append(f"manifeste du corpus illisible : {exc!r}")
    bad += tool_problems(campaign["environnement"])
    bad += journal_problems(campaign, files, folders)
    if bad:
        raise Refused(bad)
    return campaign

use std::process::{Command, Output};

fn gibiane(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_gibiane")).args(args).output().unwrap()
}

/// Writes a program to a file unique to the calling test.
fn program(name: &str, source: &[u8]) -> String {
    let path = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    std::fs::write(&path, source).unwrap();
    path.to_str().unwrap().to_owned()
}

fn text(bytes: &[u8]) -> String {
    String::from_utf8(bytes.to_vec()).unwrap()
}

#[test]
fn successful_run_with_summary() {
    let file = program("ok.dgibi", b"OPTI ECHO 0 ;\nX = 1.5 ; T = MOT 'a\"b' ;\nMESS 'X=' X ;\nFIN ;\n");
    for args in [vec!["run", "--json-summary", &file], vec![&file, "--json-summary"]] {
        let out = gibiane(&args);
        assert!(out.status.success());
        let stdout = text(&out.stdout);
        let lines: Vec<&str> = stdout.lines().collect();
        assert_eq!(lines[1], " X= 1.50000E+00");
        let json = lines[2];
        assert!(json.starts_with("{\"status\":\"ok\",\"error\":null,\"finished\":true"), "{json}");
        assert!(json.contains("\"X\":1.5e0") && json.contains(r#""T":"a\"b""#), "{json}");
    }
}

#[test]
fn laws_are_interpolated_without_rounding_errors() {
    let source = b"OPTI ECHO 0 ;
EV = EVOL MANU (PROG 0. 8.) (PROG -8444249301319684. 14073748835532804.) ; A = VARI 3. EV ;
E2 = EVOL MANU (PROG 0. 2.) (PROG 5.E-324 2.5E-323) ; B = VARI 1. E2 ;
E3 = EVOL MANU (PROG -1.E308 1.E308) (PROG -1.E308 1.E308) ;
C = VARI 1.E-100 E3 ; D = VARI 1.E100 E3 ;
FIN ;\n";
    let out = gibiane(&[&program("laws.dgibi", source), "--json-summary"]);
    assert!(out.status.success());
    let json = text(&out.stdout);
    for value in ["\"A\":-1e0", "\"B\":1.5e-323", "\"C\":1e-100", "\"D\":1e100"] {
        assert!(json.contains(value), "{value} in {json}");
    }
}

#[test]
fn heat_of_supports_coloured_curves_and_named_arrows() {
    let source = b"OPTI ECHO 0 ; OPTI DIME 2 ELEM QUA4 ;
A = 0. 0. ; B = 2. 0. ; L = DROI 4 A B ; S = L TRAN 2 (0. 1.) ; G = S POIN DROI A (0. 1.) 1.E-6 ;
MO = MODE S THERMIQUE ; MA = MATE MO K 3. ; CL = BLOQ T G ; EV = EVOL BLEU MANU (PROG 0. 1.) (PROG 0. 1.) ;
TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_THERMIQUES = CL ;
TAB.CHARGEMENT = CHAR Q (SOUR MO 7. S) EV ; TAB.TEMPS_CALCULES = PROG 0. 1. ; PASAPAS TAB ;
R = TAB.REACTIONS_THERMIQUES. 1 ; TOTAL = MAXI (RESU R) ; FIRST = MAXI (TAB.REACTIONS_THERMIQUES. 0) ABS ;
E = EVOL ROUG CHPO (TAB.TEMPERATURES. 1) L ; HOT = MAXI (EXTR E ORDO) ;
H = EVOL VERT TEMP TAB TEMPERATURES B ; LAST = EXTR (EXTR H ORDO) 2 ;
F = MANU CHPO S 2 'FX' 1. 'FY' 2. ; V = VECT F 0.1 'FX' 'FY' ROUG ; KIND = TYPE V ;
FIN ;\n";
    let out = gibiane(&[&program("heat.dgibi", source), "--json-summary"]);
    let json = text(&out.stdout);
    assert!(out.status.success(), "{json}");
    // 7 over an area of 2 leaves through the support; q L^2 / 2 K is the hottest.
    assert!((scalar_of(&json, "TOTAL") + 14.0).abs() < 1e-12);
    assert_eq!(scalar_of(&json, "FIRST"), 0.0);
    assert!((scalar_of(&json, "HOT") - 14.0 / 3.0).abs() < 1e-12);
    assert_eq!(scalar_of(&json, "HOT"), scalar_of(&json, "LAST"));
    assert!(json.contains("\"KIND\":\"VECTEUR"), "{json}");

    let wrong =
        program("wrong.dgibi", b"OPTI ECHO 0 ; E = EVOL BIDON MANU (PROG 0. 1.) (PROG 0. 1.) ;\nFIN ;\n");
    let out = gibiane(&[&wrong]);
    assert_eq!(out.status.code(), Some(1));
    assert!(text(&out.stdout).contains("BIDO"));
}

#[test]
fn a_history_reads_only_the_chosen_steps() {
    let run = |name: &str, step: usize| {
        let source = format!(
            "OPTI ECHO 0 ; OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 2. 0. ; L = DROI 1 A B ;
TAB = TABL ; TAB.TEMPS = TABL ; TAB.DEPLACEMENTS = TABL ; TAB.TEMPS. 0 = 0. ; TAB.TEMPS. 1 = 0.5 ;
TAB.DEPLACEMENTS. 1 = MANU CHPO L 1 'UX' 7. ; E = EVOL TEMP TAB (LECT {step}) 'UX' A ;
T = EXTR (EXTR E ABSC) 1 ; U = EXTR (EXTR E ORDO) 1 ;\nFIN ;\n"
        );
        let out = gibiane(&[&program(name, source.as_bytes()), "--json-summary"]);
        (out.status.code(), text(&out.stdout))
    };
    let (code, json) = run("step1.dgibi", 1);
    assert_eq!(code, Some(0), "{json}");
    assert_eq!((scalar_of(&json, "T"), scalar_of(&json, "U")), (0.5, 7.0));
    let (code, json) = run("step0.dgibi", 0);
    assert_eq!(code, Some(1));
    assert!(json.contains("au pas 0"), "{json}");
}

#[test]
fn arrows_of_any_size_are_drawn() {
    let page = |value: &str| {
        let svg = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("arrows{value}.svg"));
        let source = format!(
            "OPTI ECHO 0 ; OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 2. 0. ; L = DROI 1 A B ;
F = MANU CHPO L 1 'FX' {value} ;\nOPTI TRAC '{}' ;\nTRAC L (VECT F FX) ;\nFIN ;\n",
            svg.display()
        );
        let out = gibiane(&[&program(&format!("arrows{value}.dgibi"), source.as_bytes())]);
        assert!(out.status.success(), "{}", text(&out.stdout));
        std::fs::read_to_string(svg).unwrap()
    };
    let one = page("1.");
    assert_eq!(one.matches("<polyline").count(), 5);
    for value in ["1.E-300", "1.E-310", "5.E-324", "1.E308"] {
        assert_eq!(page(value), one, "{value}");
    }
    assert_eq!(page("0.").matches("<polyline").count(), 1);
}

/// A number of the summary.
fn scalar_of(json: &str, name: &str) -> f64 {
    let rest = json.split(&format!("\"{name}\":")).nth(1).unwrap_or_else(|| panic!("no {name} in {json}"));
    rest.split([',', '}']).next().unwrap().parse().unwrap()
}

#[test]
fn temps_prints_returns_a_table_and_refuses() {
    let source = b"OPTI ECHO 0 ; TEMPS 'ZERO' ; X = 1 + 2 ; TEMPS ; TEMPS 'IMPR' 'APPE' ;
T = TEMPS 'NOEC' ; N = T . 'OPERATEURS' . '+' . 'APPE' ; S = TEMPS 'CPU' ; FIN ;\n";
    let out = gibiane(&[&program("temps.dgibi", source), "--json-summary"]);
    assert!(out.status.success(), "{}", text(&out.stderr));
    let stdout = text(&out.stdout);
    for expected in [" temps ecoule : ", "OPERATEUR    APPELS", "\"N\":1"] {
        assert!(stdout.contains(expected), "{expected} in {stdout}");
    }
    for (name, source) in [("temps_place.dgibi", "TEMPS 'PLAC' ;"), ("temps_elap.dgibi", "TEMPS 'ELAP' ;")] {
        let out = gibiane(&[&program(name, source.as_bytes())]);
        let all = text(&out.stdout) + &text(&out.stderr);
        assert!(!out.status.success() && all.contains("NON DISPONIBLE"), "{all}");
    }
}

#[test]
fn failure_is_printed_and_changes_the_exit_code() {
    let file = program("bad.dgibi", b"OPTI ECHO 0 ;\nMESS 'debut' ;\nX = 1 + ZZ ;\nMESS 'jamais' ;\nFIN ;\n");
    let out = gibiane(&[&file, "--json-summary"]);
    assert_eq!(out.status.code(), Some(1));
    let stdout = text(&out.stdout);
    assert!(stdout.contains(" debut\n ***** ERREUR *****"), "{stdout}");
    assert!(stdout.contains("(ligne 3)") && !stdout.contains("jamais"));
    assert!(stdout.contains("\"status\":\"error\"") && stdout.contains("\"line\":3"));
}

#[test]
fn latin1_sources_are_read() {
    let file = program("latin1.dgibi", b"OPTI ECHO 0 ;\nMESS 'fl\xe8che' ;\nFIN ;\n");
    let out = gibiane(&[&file]);
    assert!(out.status.success());
    assert!(text(&out.stdout).contains("flèche"));
}

#[test]
fn usage_errors() {
    assert_eq!(gibiane(&[]).status.code(), Some(2));
    assert_eq!(gibiane(&["--nope"]).status.code(), Some(2));
    assert_eq!(gibiane(&["/no/such/file.dgibi"]).status.code(), Some(2));
    let version = gibiane(&["--version"]);
    assert!(version.status.success() && text(&version.stdout).starts_with("gibiane 0."));
}

#[test]
fn endless_loop_stops_at_the_step_limit() {
    let file = program("endless.dgibi", b"OPTI ECHO 0 ;\nREPE B 0 ;\nFIN B ;\nFIN ;\n");
    let command = |args: &[&str], variable: Option<&str>| {
        let mut c = Command::new(env!("CARGO_BIN_EXE_gibiane"));
        c.args(args).env_remove("GIBIANE_MAX_STEPS");
        if let Some(v) = variable {
            c.env("GIBIANE_MAX_STEPS", v);
        }
        c.output().unwrap()
    };
    for (args, variable, limit) in [
        (vec![file.as_str()], None, "10000000"),
        (vec![&file], Some("2000"), "2000"),
        (vec!["--max-steps", "500", &file], Some("2000"), "500"),
    ] {
        let out = command(&args, variable);
        assert_eq!(out.status.code(), Some(1));
        let stdout = text(&out.stdout);
        assert!(stdout.contains(" ***** ERREUR ***** VALEUR dans l'operateur REPETER (ligne 2)"), "{stdout}");
        assert!(stdout.contains(&format!("limite de {limit} pas")), "{stdout}");
    }
    assert_eq!(command(&["--max-steps", "0", &file], None).status.code(), Some(2));
    assert_eq!(command(&[&file, "--max-steps"], None).status.code(), Some(2));
    assert_eq!(command(&[&file], Some("beaucoup")).status.code(), Some(2));
}

#[test]
fn the_node_cap_holds_for_points_and_multipliers() {
    let head = "OPTI ECHO 0 DIME 2 ELEM SEG2 ;\nA = 0 0 ; B = 1 0 ;\n";
    // `DROI n` leaves n + 1 nodes: the cap is full, then one short of full.
    for (name, body) in [
        ("cap_point.dgibi", "L = DROI 4999999 A B ;\nP = 0 1 ;\n"),
        ("cap_bloq.dgibi", "L = DROI 4999998 A B ;\nP = 0 1 ;\nR = BLOQ UX A ;\n"),
    ] {
        let file = program(name, format!("{head}{body}MESS 'jamais' ;\nFIN ;\n").as_bytes());
        let out = gibiane(&[&file]);
        let stdout = text(&out.stdout);
        assert_eq!(out.status.code(), Some(1), "{stdout}");
        assert!(stdout.contains("***** ERREUR") && stdout.contains("5000000 au plus"), "{stdout}");
        assert!(!stdout.contains("jamais"), "{stdout}");
    }
}

#[test]
fn parse_only_checks_syntax_without_running() {
    let ok = program(
        "parse.dgibi",
        b"MESS 'jamais' ;\nX = 1 / 0 ;\nSI (X > 0) ;\nSINON SI VRAI ;\nFINSI ;\nFIN ;\n",
    );
    let bad = program("parse_bad.dgibi", b"X = 1 ;\nSI VRAI ;\nX = 2 ;\n");
    for args in [vec!["--parse-only", &ok], vec!["run", "--parse-only", &ok]] {
        let out = gibiane(&args);
        assert!(out.status.success() && out.stdout.is_empty(), "{}", text(&out.stdout));
    }
    let out = gibiane(&["--parse-only", &bad]);
    assert_eq!(out.status.code(), Some(1));
    assert!(text(&out.stdout).contains("***** ERREUR ***** SYNTAXE (ligne 2)"));
}

#[test]
fn every_corpus_program_parses() {
    let corpus = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../corpus");
    let mut pending: Vec<_> = ["v1", "analytical-variants", "wave2-analytical", "third-party-candidates"]
        .map(|d| corpus.join(d))
        .to_vec();
    let mut count = 0;
    while let Some(path) = pending.pop() {
        if path.is_dir() {
            pending.extend(std::fs::read_dir(&path).unwrap().map(|e| e.unwrap().path()));
        } else if path.extension().is_some_and(|e| e == "dgibi") {
            let out = gibiane(&["--parse-only", path.to_str().unwrap()]);
            assert!(out.status.success(), "{}: {}", path.display(), text(&out.stdout));
            count += 1;
        }
    }
    assert!(count >= 29, "only {count} programs found");
    let negative = corpus.join("negative-cases/neg_syntax_missing_semi.dgibi");
    let out = gibiane(&["--parse-only", negative.to_str().unwrap()]);
    assert_eq!(out.status.code(), Some(1));
    assert!(text(&out.stdout).contains("***** ERREUR ***** SYNTAXE (ligne 5)"));
}

/// A number of the `--json-summary` line.
fn scalar(stdout: &str, name: &str) -> f64 {
    let at = stdout.find(&format!("\"{name}\":")).unwrap_or_else(|| panic!("no {name} in {stdout}"));
    let value = &stdout[at + name.len() + 3..];
    value[..value.find([',', '}']).unwrap()].parse().unwrap()
}

fn succeeds(file: &str) -> String {
    let out = gibiane(&[file, "--json-summary"]);
    let stdout = text(&out.stdout);
    assert!(out.status.success(), "{stdout}");
    stdout
}

#[test]
fn quadratic_solid_programs() {
    let programs = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/programs");
    let run = |name: &str| succeeds(programs.join(name).to_str().unwrap());
    let near = |got: f64, expected: f64| assert!((got / expected - 1.0).abs() < 1e-9, "{got} {expected}");
    let bending = run("cu20_flexion_pure.dgibi");
    assert_eq!((scalar(&bending, "NNO"), scalar(&bending, "NEL")), (70.0, 6.0));
    near(scalar(&bending, "SMAX"), 7e10 * 1e-3 * 0.25);
    let slab = run("te10_source_volumique.dgibi");
    assert_eq!((scalar(&slab, "NNO"), scalar(&slab, "NEL")), (135.0, 48.0));
    near(scalar(&slab, "TMAX"), 20.0 + 500.0 * 16.0 / (8.0 * 15.0));
    near(scalar(&slab, "TMIL"), 20.0 + 500.0 * 1.5 * 2.5 / 30.0);
    near(scalar(&slab, "QTOT"), -500.0 * 0.4);
}

#[test]
fn volu_fills_a_closed_envelope() {
    let programs = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/programs");
    let out = succeeds(programs.join("volu_enveloppe.dgibi").to_str().unwrap());
    // A square tube of side 3 with a hole of side 1, 2 high.
    for (name, expected) in [("MW", 16.0), ("MF", 48.0), ("SZMAX", 1.0), ("SZMIN", 1.0), ("FZ", 8.0)] {
        let got = scalar(&out, name);
        assert!((got / expected - 1.0).abs() < 1e-10, "{name}: {got} for {expected}");
    }
}

/// Mesh, model, material, matrix and stresses saved by one process and used by
/// another; the exports keep every node or say so.
#[test]
fn quadratic_solids_survive_their_files() {
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR"));
    for (elem, nodes, cell, vtk) in [("CU20", 20, 25, "CELLS 1 21"), ("TE10", 27, 24, "CELLS 6 66")] {
        let path = |ext: &str| dir.join(format!("solid_{elem}.{ext}")).to_str().unwrap().to_owned();
        let (sauv, grid, ucd) = (path("sauv"), path("vtk"), path("avs"));
        let first = format!(
            "OPTI ECHO 0 DIME 3 ELEM {elem} ; OPTI SAUV '{sauv}' ;
A = 0. 0. 0. ; B = 1. 0. 0. ; S = (DROI 1 A B) TRAN 1 (0. 1. 0.) ; V = S VOLU 1 TRAN (0. 0. 1.) ;
MO = MODE V MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 200. NU 0.3 ; K = RIGI MO MA ;
F = MANU CHPO V 'T' 5. ; C = BLOQ DEPL S ; U = RESO (K ET C) (FORC FX 1. (V POIN PROC (1. 1. 1.))) ;
SG = SIGM MO MA U ; UM = MAXI U ; SM = MAXI SG ;
SAUV A B S V MO MA K C F SG ;
OPTI SORT '{grid}' ; SORT VTK V F 'T' ; OPTI SORT '{ucd}' ; SORT AVS V F 'T' ;
FIN ;
"
        );
        let saved = succeeds(&program(&format!("save_{elem}.dgibi"), first.as_bytes()));
        let second = format!(
            "OPTI ECHO 0 DIME 3 ELEM {elem} ; OPTI REST '{sauv}' ; REST ;
TY = EXTR (ELEM V TYPE) 1 ; N = NBNO V ; U = RESO (K ET C) (FORC FX 1. (V POIN PROC (1. 1. 1.))) ;
UM = MAXI U ; SM = MAXI SG ; S2 = MAXI (SIGM MO MA U) ;
FIN ;
"
        );
        let restored = succeeds(&program(&format!("restore_{elem}.dgibi"), second.as_bytes()));
        assert!(restored.contains(&format!("\"TY\":\"{elem}\"")), "{restored}");
        assert_eq!(scalar(&restored, "N"), f64::from(nodes));
        for name in ["UM", "SM"] {
            assert_eq!(scalar(&restored, name), scalar(&saved, name), "{elem} {name}");
        }
        assert_eq!(scalar(&restored, "S2"), scalar(&saved, "SM"));
        let grid = std::fs::read_to_string(&grid).unwrap();
        assert!(
            grid.contains(vtk)
                && grid.contains(&format!("CELL_TYPES {}\n{cell}\n", vtk.split(' ').nth(1).unwrap())),
            "{grid}"
        );
        // VTK lists the middle of edge 0-1 right after the corners.
        let lines: Vec<&str> = grid.lines().collect();
        let point = |i: usize| -> Vec<f64> { lines[5 + i].split(' ').map(|v| v.parse().unwrap()).collect() };
        let first_cell = lines.iter().position(|l| l.starts_with("CELLS")).unwrap() + 1;
        let ids: Vec<usize> = lines[first_cell].split(' ').skip(1).map(|v| v.parse().unwrap()).collect();
        let edges: &[[usize; 3]] = if elem == "TE10" {
            &[[0, 1, 4], [1, 2, 5], [2, 0, 6], [0, 3, 7], [1, 3, 8], [2, 3, 9]]
        } else {
            &[
                [0, 1, 8],
                [1, 2, 9],
                [2, 3, 10],
                [3, 0, 11],
                [4, 5, 12],
                [5, 6, 13],
                [6, 7, 14],
                [7, 4, 15],
                [0, 4, 16],
                [1, 5, 17],
                [2, 6, 18],
                [3, 7, 19],
            ]
        };
        for &[a, b, m] in edges {
            for k in 0..3 {
                assert_eq!(point(ids[m])[k], 0.5 * (point(ids[a])[k] + point(ids[b])[k]), "{elem} {a} {b}");
            }
        }
        let ucd = std::fs::read_to_string(&ucd).unwrap();
        assert!(ucd.contains(if elem == "TE10" { "1 1 tet " } else { "1 1 hex " }), "{ucd}");
    }
}

/// Damped oscillators whose matrices, products or dampings are at the limits of
/// the numbers, run by the binary in every order of assembly. The response is
/// `(g + i c) / (g2 + c2)`, with `g` and `c` in units of the load.
#[test]
fn harmonic_programs_at_the_limits_of_the_numbers() {
    // Springs, masses, pulsation, dashpot, load.
    type Case = (&'static [f64], &'static [f64], f64, f64, f64);
    let cases: [Case; 8] = [
        (&[2e-100], &[1e300], 1e-200, 0.0, 1e-100),
        (&[2e100], &[1e-300], 1e200, 0.0, 1e100),
        (&[5e-324], &[], 1.0, 5e-324, 5e-324),
        (&[1e16, 1.0], &[1e16], 1.0, 1e-310, 1.0),
        (&[1e16, 1.0], &[1e16], 1.0, 1.0, 1.0),
        (&[1e12, 1.0], &[1e12], 1.0, 1.0, 1.0),
        (&[1e308, 1e-305], &[1e308], 1.0, 1e-305, 1e-305),
        (&[1e308, 5e-324], &[1e308], 1.0, 5e-324, 5e-324),
    ];
    for (n, (springs, masses, w, damping, load)) in cases.into_iter().enumerate() {
        let mut parts: Vec<String> =
            springs.iter().map(|k| format!("(IMPE (RIGI UX {k:?} P) RAIDEUR)")).collect();
        parts.extend(masses.iter().map(|m| format!("(IMPE (MASS UX {m:?} P) {w:?} MASSE)")));
        if damping > 0.0 {
            parts.push(format!("(IMPE (AMOR 1. (RIGI UX {damping:?} P)) {w:?} AMORTISSEMENT)"));
        }
        // What is left once the large terms cancel, by hand for each case.
        let gap = if springs.len() == 2 {
            springs[1] / load
        } else {
            springs[0] / load - masses.first().map_or(0.0, |m| m * w / load * w)
        };
        let c = damping / load * w;
        let want = [gap / (gap * gap + c * c), c / (gap * gap + c * c)];
        for turn in 0..2 * parts.len() {
            let mut order = parts.clone();
            order.rotate_left(turn % parts.len());
            if turn >= parts.len() {
                order.reverse();
            }
            for solve in ["RESO", "KRES"] {
                let source = format!(
                    "OPTI ECHO 0 ; OPTI DIME 2 ELEM SEG2 ;\nP = 0. 0. ;\nU = {solve} ({}) (FORC FX {load:?} P) ;\n\
                     UR = EXTR U UX P ; UI = EXTR U IUX P ;\nFIN ;\n",
                    order.join(" ET\n ")
                );
                let file = program(&format!("harmonic_{n}_{turn}_{solve}.dgibi"), source.as_bytes());
                let stdout = succeeds(&file);
                let got = [scalar(&stdout, "UR"), scalar(&stdout, "UI")];
                let close = got.iter().zip(want).all(|(a, b)| (a - b).abs() <= 1e-12);
                assert!(close, "{got:?} instead of {want:?}\n{source}");
            }
        }
    }
}

/// True resonances and results beyond the largest number are refused alike.
#[test]
fn harmonic_programs_without_a_solution() {
    for (n, (matrix, why)) in [
        ("(IMPE (RIGI UX 1.E-100 P) RAIDEUR) ET (IMPE (MASS UX 1.E300 P) 1.E-200 MASSE)", "SINGULIERE"),
        ("(IMPE (RIGI UX 1.E100 P) RAIDEUR) ET (IMPE (MASS UX 1.E-300 P) 1.E200 MASSE)", "SINGULIERE"),
        ("(IMPE (RIGI UX 1.E308 P) RAIDEUR) ET (IMPE (MASS UX 1.E308 P) 1. MASSE)", "SINGULIERE"),
        ("(IMPE (RIGI UX 1. P) RAIDEUR) ET (IMPE (MASS UX 1. P) 1.E155 MASSE)", "plus grand reel"),
        ("(IMPE (RIGI UX 1.E308 P) RAIDEUR) ET (IMPE (RIGI UX 1.E308 P) RAIDEUR)", "plus grand reel"),
    ]
    .into_iter()
    .enumerate()
    {
        for solve in ["RESO", "KRES"] {
            let source = format!(
                "OPTI ECHO 0 ; OPTI DIME 2 ELEM SEG2 ;\nP = 0. 0. ;\nU = {solve} ({matrix}) (FORC FX 1. P) ;\nFIN ;\n"
            );
            let out = gibiane(&[&program(&format!("refused_{n}_{solve}.dgibi"), source.as_bytes())]);
            assert_eq!(out.status.code(), Some(1), "{source}");
            assert!(text(&out.stdout).contains(why), "{}", text(&out.stdout));
        }
    }
}

/// Runs `body` with both solvers, on the matrix `K` as it is and through `IMPE`,
/// where `SOLVE` stands for the solver and its matrix.
fn each_static_solver(name: &str, body: &str, mut check: impl FnMut(&Output, &str)) {
    for solve in ["RESO K", "RESO (IMPE K RAIDEUR)", "KRES K", "KRES (IMPE K RAIDEUR)"] {
        let source = format!(
            "OPTI ECHO 0 ; OPTI DIME 2 ELEM SEG2 ;\nP = 0. 0. ; Q = 1. 0. ; R = 2. 0. ;\n{}\nFIN ;\n",
            body.replace("SOLVE", solve)
        );
        let file = format!("{name}_{}_{}.dgibi", &solve[..4], solve.contains("IMPE"));
        check(&gibiane(&["--json-summary", &program(&file, source.as_bytes())]), &source);
    }
}

/// A bar on two equal springs under two equal loads moves by load over spring,
/// however large that quotient is and however small the load.
#[test]
fn small_loads_on_soft_supports() {
    for gain in [10, 30, 40] {
        let k = 2.0_f64.powi(-gain);
        for load in [5e-324, 1e-310, 1e-300, 1.0, 1e290, 1e308] {
            let body = format!(
                "L = DROI 1 P Q ; MO = MODE L MECANIQUE ELASTIQUE BARR ;\n\
                 MA = MATE MO YOUN 1. NU 0. RHO 0. SECT 1. ;\n\
                 K = (RIGI MO MA) ET (BLOQ UY L) ET (RIGI UX {k:?} P) ET (RIGI UX {k:?} Q) ;\n\
                 U = SOLVE ((FORC FX {load:?} P) ET (FORC FX {load:?} Q)) ;\n\
                 A = EXTR U UX P ; B = EXTR U UX Q ;"
            );
            let want = load / k;
            each_static_solver(&format!("soft_{gain}_{load:e}"), &body, |out, source| {
                let stdout = text(&out.stdout);
                if want.is_infinite() {
                    assert_eq!(out.status.code(), Some(1), "{source}");
                    return assert!(stdout.contains("la solution depasse le plus grand reel"), "{stdout}");
                }
                assert!(out.status.success(), "{stdout}\n{source}");
                for name in ["A", "B"] {
                    let got = scalar(&stdout, name);
                    assert!((got / want - 1.0).abs() < 1e-9, "{got:e} instead of {want:e}\n{source}");
                }
            });
        }
    }
}

/// On both sides of a blocked point, or on separate springs, each load gives its
/// own displacement, even with the other one at the other end of the numbers.
#[test]
fn loads_at_both_ends_of_the_numbers() {
    let bars = "L = (DROI 3 P Q) ET (DROI 3 Q R) ; MO = MODE L MECANIQUE ELASTIQUE BARR ;\n\
                MA = MATE MO YOUN 1. NU 0. RHO 0. SECT 1. ;\n\
                K = (RIGI MO MA) ET (BLOQ UY L) ET (BLOQ UX Q) ;";
    let springs = "K = (RIGI UX 1. P) ET (RIGI UX 1. R) ;";
    for (name, matrix) in [("bars", bars), ("springs", springs)] {
        for (large, small) in [(1e300, 1e-310), (1.7e308, 5e-324)] {
            let body = format!(
                "{matrix}\nU = SOLVE ((FORC FX {large:?} P) ET (FORC FX {small:?} R)) ;\n\
                 A = EXTR U UX P ; B = EXTR U UX R ;"
            );
            each_static_solver(&format!("ends_{name}_{large:e}"), &body, |out, source| {
                let stdout = text(&out.stdout);
                assert!(out.status.success(), "{stdout}\n{source}");
                assert!((scalar(&stdout, "A") / large - 1.0).abs() < 1e-12, "{stdout}");
                assert!((scalar(&stdout, "B") - small).abs() <= 1e-12 * small, "{stdout}");
            });
        }
    }
}

/// Two relations almost alike, `P - Q = v` and `P - (1 + e) Q = w`, on springs `k`:
/// `Q` moves by `(v - w) / e`, and the multipliers are near `k (P + Q) / e`. Their
/// sum is what the springs carry.
#[test]
fn reactions_of_close_relations_balance_the_springs() {
    let overflow = Err("la solution depasse le plus grand reel");
    for (n, (k, v, w, want)) in [
        (1.0, 1e280, -1e280, Ok(2e290)),
        (1.0, 1e287, -1e287, Ok(2e297)),
        (1.0, 1.0, -1.0, Ok(2e10)),
        (1.0, 1e-300, -1e-300, Ok(2e-290)),
        (1e-20, 1e290, -1e290, Ok(2e300)),
        (1e20, 1e260, -1e260, Ok(2e270)),
        // Only the terms of the combined value are too large, or its load.
        (1e-20, 1e300, 1e300, Ok(0.0)),
        // Multipliers near 4e310: no field can hold them.
        (1.0, 1e290, -1e290, overflow),
        (1.0, 1e300, 1e300, overflow),
        (1.0, 1e300, -1e300, overflow),
        (1e-20, 1e300, -1e300, overflow),
    ]
    .into_iter()
    .enumerate()
    {
        let body = format!(
            "C1 = RELA 1. UX P - 1. UX Q ; C2 = RELA 1. UX P - 1.0000000001 UX Q ;\n\
             K = (RIGI UX {k:?} P) ET (RIGI UX {k:?} Q) ET C1 ET C2 ;\n\
             U = SOLVE ((DEPI C1 {v:?}) ET (DEPI C2 ({w:?}))) ; T = REAC K U ;\n\
             A = EXTR U UX P ; B = EXTR U UX Q ; FA = EXTR T FX P ; FB = EXTR T FX Q ;"
        );
        each_static_solver(&format!("relations_{n}"), &body, |out, source| {
            let stdout = text(&out.stdout);
            match want {
                Ok(q) => {
                    assert!(out.status.success(), "{stdout}\n{source}");
                    let p = q + v;
                    // The multipliers are some 1e10 times the reactions, which
                    // keep the six digits this leaves.
                    for (name, want, size) in
                        [("A", p, p), ("B", q, p), ("FA", k * p, k * p), ("FB", k * q, k * p)]
                    {
                        let got = scalar(&stdout, name);
                        assert!(
                            (got - want).abs() <= 1e-5 * size.abs(),
                            "{name} = {got:e}, not {want:e}\n{source}"
                        );
                    }
                }
                Err(why) => {
                    assert_eq!(out.status.code(), Some(1), "{stdout}\n{source}");
                    assert!(stdout.contains(why), "{stdout}");
                }
            }
        });
    }
}

/// `P` gathers the forces of `Q`, `R` and `S` times `factor`, whatever their sizes
/// and their order.
#[test]
fn reactions_gather_forces_of_every_size() {
    for (n, (factor, forces, want)) in [
        (1.0, [1e300, -1e300, 1e-300], Some(-1e-300)),
        (1.0, [1e300, -1e300, -5e-324], Some(5e-324)),
        (1.0, [1e300, -1e300, 0.0], Some(0.0)),
        (1.0, [1.5e308, -1.5e308, 5e-324], Some(-5e-324)),
        // A partial sum is too large, or each product.
        (1.0, [1.5e308, 1.5e308, -1.5e308], Some(-1.5e308)),
        (1e10, [1e300, -1e300, 1e-300], Some(-1e-290)),
        // The total is too large.
        (1.0, [1e308, 1e308, -1e307], None),
        (1.0, [1.7e308, 1.7e308, 1e-300], None),
        (1e10, [1e300, 1e-300, 0.0], None),
    ]
    .into_iter()
    .enumerate()
    {
        for (m, order) in
            [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]].into_iter().enumerate()
        {
            let [q, r, s] = order.map(|i| forces[i]);
            let body = format!(
                "S = 3. 0. ; C1 = RELA {factor:?} UX P + 1. UX Q ; C2 = RELA {factor:?} UX P + 1. UX R ;\n\
                 C3 = RELA {factor:?} UX P + 1. UX S ; CB = BLOQ UX P ;\n\
                 K = (RIGI UX 1. P) ET (RIGI UX 1. Q) ET (RIGI UX 1. R) ET (RIGI UX 1. S)\n\
                 ET C1 ET C2 ET C3 ET CB ;\n\
                 U = SOLVE ((FORC FX ({q:?}) Q) ET (FORC FX ({r:?}) R) ET (FORC FX ({s:?}) S)) ;\n\
                 T = REAC (C1 ET C2 ET C3) U ;\n\
                 A = EXTR T FX P ; B = EXTR T FX Q ; C = EXTR T FX R ; D = EXTR T FX S ;"
            );
            each_static_solver(&format!("gathered_{n}_{m}"), &body, |out, source| {
                let stdout = text(&out.stdout);
                let Some(want) = want else {
                    assert_eq!(out.status.code(), Some(1), "{stdout}\n{source}");
                    return assert!(stdout.contains("depasse le plus grand reel"), "{stdout}");
                };
                assert!(out.status.success(), "{stdout}\n{source}");
                for (name, want) in [("A", want), ("B", -q), ("C", -r), ("D", -s)] {
                    let got = scalar(&stdout, name);
                    assert!(
                        (got - want).abs() <= 1e-12 * want.abs(),
                        "{name} = {got:e}, not {want:e}\n{source}"
                    );
                }
            });
        }
    }
}

/// `P`, blocked, is tied to five points whose forces add up to 1. The multiplier
/// that blocks it gathers them whatever the order of the relations.
#[test]
fn blocked_point_gathers_forces_in_any_order() {
    let mut orders = vec![vec![]];
    for _ in 0..5 {
        let longer =
            |o: &Vec<u8>| (1..=5).filter(|c| !o.contains(c)).map(|c| [&o[..], &[c]].concat()).collect();
        orders = orders.iter().flat_map(|o| -> Vec<Vec<u8>> { longer(o) }).collect();
    }
    assert_eq!(orders.len(), 120);
    for order in orders {
        let name: String = order.iter().map(u8::to_string).collect();
        let relations = order.iter().map(|c| format!("C{c}")).collect::<Vec<_>>().join(" ET ");
        let body = format!(
            "S = 3. 0. ; V = 4. 0. ; W = 5. 0. ; CB = BLOQ UX P ;\n\
             C1 = RELA 1. UX P + 1. UX Q ; C2 = RELA 1. UX P + 1. UX R ; C3 = RELA 1. UX P + 1. UX S ;\n\
             C4 = RELA 1. UX P + 1. UX V ; C5 = RELA 1. UX P + 1. UX W ;\n\
             CC = {relations} ;\n\
             K = (RIGI UX 1. P) ET (RIGI UX 1. Q) ET (RIGI UX 1. R) ET (RIGI UX 1. S)\n\
             ET (RIGI UX 1. V) ET (RIGI UX 1. W) ET CC ET CB ;\n\
             U = SOLVE ((FORC FX 1.E100 Q) ET (FORC FX 1.E50 R) ET (FORC FX 1. S)\n\
             ET (FORC FX (-1.E50) V) ET (FORC FX (-1.E100) W)) ;\n\
             A = EXTR (REAC CC U) FX P ; B = EXTR (REAC CB U) FX P ;"
        );
        each_static_solver(&format!("order_{name}"), &body, |out, source| {
            let stdout = text(&out.stdout);
            assert!(out.status.success(), "{stdout}\n{source}");
            for (name, want) in [("A", -1.0), ("B", 1.0)] {
                assert!((scalar(&stdout, name) - want).abs() < 1e-12, "{stdout}\n{source}");
            }
        });
    }
}

/// The same forces on springs of very different sizes, or with nothing to hold
/// the points: the solution is right, or refused, but never not a number.
#[test]
fn cancelling_forces_on_extreme_or_missing_springs() {
    let ties = "C1 = RELA 1. UX P + 1. UX Q ; C2 = RELA 1. UX P + 1. UX R ;\n\
                C3 = RELA 1. UX P + 1. UX S ; CC = C1 ET C2 ET C3 ;";
    let loads = "(FORC FX 1.E100 Q) ET (FORC FX (-1.E100) R) ET (FORC FX 1. S)";
    for (n, k) in [[1e150, 1e-150, 1.0], [0.0, 1e-6, 1e12], [1e-150, 1.0, 1e150], [0.0, 1e-300, 1e300]]
        .iter()
        .enumerate()
    {
        let [p, q, r] = k;
        let body = format!(
            "S = 3. 0. ; CB = BLOQ UX P ; {ties}\n\
             K = (RIGI UX {p:?} P) ET (RIGI UX {q:?} Q) ET (RIGI UX {r:?} R) ET CC ET CB ;\n\
             U = SOLVE ({loads}) ;\n\
             A = EXTR (REAC CC U) FX P ; B = EXTR (REAC CB U) FX P ;"
        );
        each_static_solver(&format!("springs_{n}"), &body, |out, source| {
            let stdout = text(&out.stdout);
            // Pivots this far apart may pass for a mechanism, but not for `RESO` in
            // the first two cases.
            if !out.status.success() && !(n < 2 && source.contains("RESO K ")) {
                return assert!(stdout.contains("matrice singuliere"), "{stdout}\n{source}");
            }
            assert!(out.status.success(), "{stdout}\n{source}");
            for (name, want) in [("A", -1.0), ("B", 1.0)] {
                assert!((scalar(&stdout, name) - want).abs() < 1e-12, "{stdout}\n{source}");
            }
        });
    }
    let body = format!("S = 3. 0. ; {ties}\nK = (RIGI UX 0. P) ET CC ;\nU = SOLVE ({loads}) ;");
    each_static_solver("springs_missing", &body, |out, source| {
        let stdout = text(&out.stdout);
        assert_eq!(out.status.code(), Some(1), "{stdout}\n{source}");
        assert!(stdout.contains("matrice singuliere"), "{stdout}");
    });
}

/// Every multiplier is a number, not the sum of the two that `REAC` is asked for.
#[test]
fn reactions_beyond_the_largest_number_are_refused() {
    let body = "S = 3. 0. ; C1 = RELA 1. UX P + 1. UX Q ; C2 = RELA 1. UX P + 1. UX R ;\n\
                C3 = RELA 1. UX P + 1. UX S ; CB = BLOQ UX P ;\n\
                K = (RIGI UX 1. P) ET (RIGI UX 1. Q) ET (RIGI UX 1. R) ET (RIGI UX 1. S)\n\
                ET C1 ET C2 ET C3 ET CB ;\n\
                U = SOLVE ((FORC FX 1.E308 Q) ET (FORC FX 1.E308 R) ET (FORC FX (-1.E308) S)) ;\n\
                T = REAC (C1 ET C2) U ;";
    each_static_solver("gathered_too_large", body, |out, source| {
        let stdout = text(&out.stdout);
        assert_eq!(out.status.code(), Some(1), "{stdout}\n{source}");
        assert!(stdout.contains("REAC : une reaction FX depasse le plus grand reel"), "{stdout}");
    });
}

/// Values that contradict each other are refused even if the comparison overflows.
#[test]
fn contradictory_values_beyond_the_range() {
    let body = "C1 = BLOQ UX P ; C2 = RELA 1.E10 UX P ; K = (RIGI UX 1. P) ET C1 ET C2 ;\n\
                U = SOLVE ((DEPI C1 1.E300) ET (DEPI C2 5.)) ;";
    each_static_solver("contradictory", body, |out, source| {
        let stdout = text(&out.stdout);
        assert_eq!(out.status.code(), Some(1), "{stdout}\n{source}");
        assert!(stdout.contains("valeurs imposees contradictoires"), "{stdout}");
    });
}

/// Runs `body` with `RESO` and returns the scalars it names.
fn run_static<const N: usize>(name: &str, body: &str, names: [&str; N]) -> [f64; N] {
    let source = format!(
        "OPTI ECHO 0 ; OPTI DIME 2 ELEM SEG2 ;\nP = 0. 0. ; Q = 1. 0. ; R = 2. 0. ; S = 3. 0. ;\n{body}\nFIN ;\n"
    );
    let out = gibiane(&["--json-summary", &program(&format!("{name}.dgibi"), source.as_bytes())]);
    let stdout = text(&out.stdout);
    assert!(out.status.success(), "{stdout}\n{source}");
    names.map(|name| scalar(&stdout, name))
}

/// Stops of `P` next to a part that moves by `far`, the whole at any scale: `P`
/// stops at 1 or -1 and only pushes on its stops, whatever happens far away.
#[test]
fn stops_ignore_what_moves_far_away() {
    let springs = "K0 = (RIGI UX 1. P) ET (RIGI UX 1. Q) ;";
    // The relation between Q and S does not concern P either.
    let relation = "K0 = (RIGI UX 1. P) ET (RIGI UX 1. Q) ET (RIGI UX 1. S) ET (RELA 1. UX Q - 1. UX S) ;";
    // Two units long with a section of 2: a stiffness of 1 as well.
    let bars = "L = (DROI 3 P R) ET (DROI 3 R Q) ; MO = MODE L MECANIQUE ELASTIQUE BARR ;\n\
                MA = MATE MO YOUN 1. NU 0. RHO 0. SECT 2. ;\n\
                K0 = (RIGI MO MA) ET (BLOQ UY L) ET (BLOQ UX R) ;";
    for (n, matrix) in [springs, relation, bars].into_iter().enumerate() {
        for far in [0.0, 1.0, 1e14, 1e200, -1e200] {
            for scale in [1e-300, 1e-100, 1.0, 1e100] {
                for (m, (load, moves, action)) in
                    [(2.0, 1.0, -1.0), (0.5, 0.5, 0.0), (-0.5, -0.5, 0.0), (-3.0, -1.0, 2.0), (1.0, 1.0, 0.0)]
                        .into_iter()
                        .enumerate()
                {
                    let body = format!(
                        "{matrix}\nCH = BLOQ MAXI UX P ; CB = BLOQ MINI UX P ; K = K0 ET CH ET CB ;\n\
                         F = (FORC FX ({:?}) P) ET (FORC FX ({:?}) Q) ;\n\
                         U = RESO K (F ET (DEPI CH {scale:?}) ET (DEPI CB (-{scale:?}))) ;\n\
                         A = EXTR U UX P ; T = EXTR (REAC (CH ET CB) U) FX P ;",
                        load * scale,
                        far * scale
                    );
                    let [a, t] = run_static(&format!("far_{n}_{far:e}_{scale:e}_{m}"), &body, ["A", "T"]);
                    let near = |got: f64, want: f64| (got / scale - want).abs() < 1e-11;
                    assert!(near(a, moves) && near(t, action), "{a:e} {t:e}\n{body}");
                }
            }
        }
    }
}

/// Only its stops hold `P`: a wrong one that pulls is released even when its
/// force is small next to a distant one.
#[test]
fn stops_that_pull_are_released() {
    for far in [0.0, 1e200] {
        for (load, moves) in [(2.0, 1.0), (-2.0, -1.0)] {
            let body = format!(
                "CH = BLOQ MAXI UX P ; CB = BLOQ MINI UX P ; K = (RIGI UX 1. Q) ET CH ET CB ;\n\
                 F = (FORC FX ({load:?}) P) ET (FORC FX {far:?} Q) ;\n\
                 U = RESO K (F ET (DEPI CH 1.) ET (DEPI CB (-1.))) ;\n\
                 A = EXTR U UX P ; T = EXTR (REAC (CH ET CB) U) FX P ;"
            );
            let got = run_static(&format!("pull_{far:e}_{load}"), &body, ["A", "T"]);
            assert_eq!(got, [moves, -load], "{body}");
        }
    }
}

/// A stiff and a soft bar held by stops alone are nearly singular without them.
/// Their failure to converge must not hide behind a part that moves much more.
#[test]
fn a_part_held_by_its_stops_is_judged_alone() {
    for far in [0.0, 1e60, 1e110, 1e200] {
        let body = format!(
            "M1 = MODE (DROI 1 P Q) MECANIQUE ELASTIQUE BARR ; M2 = MODE (DROI 1 Q R) MECANIQUE ELASTIQUE BARR ;\n\
             K = (RIGI M1 (MATE M1 YOUN 74.91230578360981 NU 0. RHO 0. SECT 1.))\n\
             ET (RIGI M2 (MATE M2 YOUN 5.453566846025433E-2 NU 0. RHO 0. SECT 1.))\n\
             ET (BLOQ UY (P ET Q ET R)) ET (RIGI UX 1. S) ;\n\
             CH = BLOQ MAXI UX P ; CB = BLOQ MINI UX P ; CR = BLOQ MINI UX R ;\n\
             F = (FORC FX 2. P) ET (FORC FX 3. R) ET (FORC FX {far:?} S) ;\n\
             U = RESO (K ET CH ET CB ET CR) (F ET (DEPI CH 0.5) ET (DEPI CB (-0.9)) ET (DEPI CR (-0.7))) ;\n\
             A = EXTR U UX P ; B = EXTR U UX S ; T = EXTR (REAC (CH ET CB) U) FX P ;"
        );
        let [a, b, t] = run_static(&format!("alone_{far:e}"), &body, ["A", "B", "T"]);
        assert!((a - 0.5).abs() < 1e-12 && b == far && (t + 5.0).abs() < 1e-10, "{a:e} {b:e} {t:e}\n{body}");
    }
}

/// A spring so soft that it takes a displacement of 5e199 to push `P` onto its
/// stop: `0.6 + 0.5` against 1.
#[test]
fn a_far_displacement_pushes_through_a_soft_spring() {
    let body = "MO = MODE (DROI 1 P Q) MECANIQUE ELASTIQUE BARR ;\n\
                K = (RIGI MO (MATE MO YOUN 1.E-200 NU 0. RHO 0. SECT 1.)) ET (BLOQ UY (P ET Q))\n\
                ET (RIGI UX 1. P) ET (RIGI UX 1.E-200 Q) ;\n\
                C = BLOQ MAXI UX P ; U = RESO (K ET C) ((FORC FX 0.6 P) ET (FORC FX 1. Q) ET (DEPI C 1.)) ;\n\
                A = EXTR U UX P ; B = EXTR U UX Q ; T = EXTR (REAC C U) FX P ;";
    let [a, b, t] = run_static("soft_push", body, ["A", "B", "T"]);
    assert!(a == 1.0 && (b / 5e199 - 1.0).abs() < 1e-12 && (t + 0.1).abs() < 1e-12, "{a:e} {b:e} {t:e}");
}

/// `1.E-2147483648` made the interpreter panic, in debug and in release.
#[test]
fn extreme_exponents_are_numbers_or_errors() {
    let mut zeros = vec!["1.E-1001".to_owned(), "FLOT '1.E-2147483648'".to_owned()];
    zeros.push(format!("0.{}1", "0".repeat(100_000)));
    for size in ["2147483647", "2147483648", "2147483649", "9223372036854775809", "99999999999999999999999"] {
        zeros.extend(["1.E-", "10.E-", "0.1E-", "1.D-", "0.E", "0.E-"].map(|start| format!("{start}{size}")));
        zeros.extend([
            format!("1.E-{size} * 1.E300"),
            format!("1.E-{size} ** 2."),
            format!("ABS (-1.E-{size})"),
        ]);
        let file = program("large.dgibi", format!("MESS 1.E{size} ; FIN ;\n").as_bytes());
        let out = gibiane(&[&file]);
        assert_eq!(out.status.code(), Some(1));
        assert!(text(&out.stdout).contains("flottant hors limites") && out.stderr.is_empty(), "{out:?}");
    }
    for zero in zeros {
        let file =
            program("small.dgibi", format!("OPTI ECHO 0 ;\nX = {zero} ; MESS X ;\nFIN ;\n").as_bytes());
        let out = gibiane(&[&file]);
        assert!(out.status.success() && out.stderr.is_empty(), "{zero:.60}: {out:?}");
        assert!(text(&out.stdout).ends_with(" 0.00000E+00\n"), "{zero:.60}: {out:?}");
    }
}

/// Masses `1e16 - 9999999999999997` and `1e16 - 9999999999999999` on a spring of
/// 400 under a force of 400: one step of 0.25 gives `800 / (64 m + 400)`.
#[test]
fn masses_written_with_sixteen_digits() {
    let programs =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../corpus/newmark-dyne/numbers/original");
    for (name, m) in [("decimal-three.dgibi", 3.0), ("decimal-one.dgibi", 1.0)] {
        let out = gibiane(&[programs.join(name).to_str().unwrap()]);
        let stdout = text(&out.stdout);
        assert!(out.status.success(), "{stdout}");
        let line = stdout.lines().find_map(|l| l.trim().strip_prefix("GBM u1_1 =")).unwrap();
        let (found, expected) = (line.trim().parse::<f64>().unwrap(), 800.0 / (64.0 * m + 400.0));
        assert!((found - expected).abs() < 1e-14, "{found} au lieu de {expected}");
    }
    // `1.E14 ** 0.5` with written numbers leaves 1e-6 of `64 m + k`: `800 / 1e-6`.
    for name in ["mixed-split.dgibi", "mixed-cross.dgibi"] {
        let out = gibiane(&[programs.join(name).to_str().unwrap()]);
        assert!(text(&out.stdout).contains(" U1 U2 U3 8.00000E+08"), "{}", text(&out.stdout));
    }
    // A root with a round-off leaves 1e-9, of which it decides.
    let out = gibiane(&[programs.join("mixed-near.dgibi").to_str().unwrap()]);
    assert!(text(&out.stdout).contains("la matrice d'un pas ne se distingue pas"), "{}", text(&out.stdout));
}

/// `VENV` on values that `cargo test` does not set.
#[test]
fn environment_variables_reach_the_program() {
    let file = program("venv.dgibi", b"OPTI ECHO 0 ;\nX = VENV 'GIB_1' ; N = 3 ;\nFIN ;\n");
    let run = |value: Option<&std::ffi::OsStr>| {
        let mut c = Command::new(env!("CARGO_BIN_EXE_gibiane"));
        c.args([&file, "--json-summary"]).env_remove("GIB_1");
        if let Some(v) = value {
            c.env("GIB_1", v);
        }
        c.output().unwrap()
    };
    for (value, expected) in
        [(None, " "), (Some(""), ""), (Some("Un Mot"), "Un Mot"), (Some("/a/b=c"), "/a/b=c")]
    {
        let out = run(value.map(std::ffi::OsStr::new));
        assert!(out.status.success());
        assert!(text(&out.stdout).contains(&format!("\"X\":\"{expected}\"")), "{}", text(&out.stdout));
    }
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStrExt;
        let out = run(Some(std::ffi::OsStr::from_bytes(b"\xff")));
        assert_eq!(out.status.code(), Some(1));
        assert!(text(&out.stdout).contains("UTF-8"));
    }
}

/// `ERRE 0` closes many checks of test programs; the exit code tells them from
/// the others.
#[test]
fn erre_zero_leaves_the_exit_code_at_zero() {
    for (code, exit) in [("0", 0), ("5", 1)] {
        let source = format!("OPTI ECHO 0 ;\nERRE {code} ;\nMESS 'suite' ;\nFIN ;\n");
        let out = gibiane(&[&program(&format!("erre{code}.dgibi"), source.as_bytes())]);
        assert_eq!(out.status.code(), Some(exit));
        assert_eq!(text(&out.stdout).contains(" suite"), exit == 0);
    }
}

/// `PREC` of the notice, `PRECONT` of the engine and a `LIBRE` load kept by a
/// file, through the binary.
#[test]
fn prestress_and_libre_loads() {
    let sauv = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("cli_libre.sauv");
    let sauv = sauv.to_str().unwrap();
    let source = format!(
        "OPTI ECHO 0 DIME 2 MODE PLAN CONT ELEM SEG2 ;
A = 0. 0. ; B = 10. 0. ; L = DROI 5 A B ;
MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 2.E11 NU 0.3 SECT 1.E-3 ;
T = TABL ; T.'PHIF' = 0.05 ; T.'RH10' = 0. ;
P = PREC MO MA 1.E6 T ; S = MAXI (EXCO SMXX P) ;
R = PRECONT L 'TENS' 1000. 'PHI' 0.05 'ANCR' A ; TB = EXTR R.TENSION TENS B ;
Q = 0. 1. ; C = CHAR 'MECA' (FORC FX 1. Q) (EVOL MANU (PROG 0. 1.) (PROG 1. 1.)) 'LIBRE' ; OPTI SAUV '{sauv}' ; SAUV C ;
TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.TEMPS_CALCULES = PROG 1. ;
TAB.BLOCAGES_MECANIQUES = (BLOQ DEPL A) ET (BLOQ UY L) ;
OPTI REST '{sauv}' ; REST ; TAB.CHARGEMENT = C ; PASAPAS TAB ;
FIN ;
"
    );
    let file = program("prestress.dgibi", source.as_bytes());
    let out = gibiane(&[&file, "--json-summary"]);
    let stdout = text(&out.stdout);
    let expected = 1e9 * (1.0 - (-0.1f64).exp()) / 0.1;
    assert!((scalar(&stdout, "S") / expected - 1.0).abs() < 1e-12, "{stdout}");
    assert!((scalar(&stdout, "TB") / (1000.0 * (-0.5f64).exp()) - 1.0).abs() < 1e-12, "{stdout}");
    assert_eq!(out.status.code(), Some(1), "{stdout}");
    assert!(stdout.contains("LIBRE hors des noeuds du modele NON DISPONIBLE"), "{stdout}");
}

/// A draw-in that takes the whole elongation is refused by `PREC` and by
/// `PRECONT` even when the friction underflows the far tensions.
#[test]
fn prestress_draw_in_under_strong_friction() {
    let run = |name: &str, phi: &str, slip: Option<&str>| {
        let (table, recu) = slip.map_or_else(Default::default, |g| {
            (format!("T.'GANC' = {g} ;"), format!("'RECU' {g} 'YOUN' 2.E11 'SECT' 1.E-3"))
        });
        let call = if name == "PREC" {
            format!(
                "T = TABL ; T.'PHIF' = {phi} ; T.'RH10' = 0. ; {table}\n\
                 P = PREC MO MA 1.E6 T A ; S = MAXI (EXCO EFFX P) ;"
            )
        } else {
            format!("R = PRECONT L 'TENS' 1.E6 'PHI' {phi} 'ANCR' A {recu} ;\nS = EXTR R.TENSION TENS A ;")
        };
        let source = format!(
            "OPTI ECHO 0 DIME 2 MODE PLAN CONT ELEM SEG2 ;\nA = 0. 0. ; B = 10. 0. ; L = DROI 5 A B ;\n\
             MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 2.E11 SECT 1.E-3 ;\n{call}\nFIN ;\n"
        );
        let case = format!("draw_{name}_{phi}_{}.dgibi", slip.unwrap_or("none"));
        let out = gibiane(&[&program(&case, source.as_bytes()), "--json-summary"]);
        (out.status.code(), text(&out.stdout))
    };
    for name in ["PREC", "PRECONT"] {
        for (phi, slip) in
            [("512.", "9.765625E-6"), ("512.", "9.765626E-6"), ("512.", "1.E-5"), ("0.", "0.05")]
        {
            let (code, stdout) = run(name, phi, Some(slip));
            assert_eq!(code, Some(1), "{name} {phi} {slip}: {stdout}");
            assert!(stdout.contains("\"kind\":\"VALEUR\""), "{name} {phi} {slip}: {stdout}");
            assert!(stdout.contains("atteint ou depasse l'allongement"), "{name} {phi} {slip}: {stdout}");
        }
    }
    // `PREC` gives the mean force of the first element, 2 m long, `PRECONT` the
    // tension at the anchorage.
    for (phi, slip, mean, anchorage) in [
        ("512.", Some("5.E-6"), (1e6 / 512.0 - 1000.0) / 2.0, 1e6 * (1.0 - 0.512f64.sqrt()).powi(2)),
        ("500.", None, 1e6 / 1000.0, 1e6),
        ("0.", Some("0.025"), 5e5, 5e5),
    ] {
        for (name, want) in [("PREC", mean), ("PRECONT", anchorage)] {
            let (code, stdout) = run(name, phi, slip);
            assert_eq!(code, Some(0), "{name} {phi} {slip:?}: {stdout}");
            assert!((scalar(&stdout, "S") / want - 1.0).abs() < 1e-12, "{name} {phi} {slip:?}: {stdout}");
        }
    }
}

/// What `PREC` and `LIBRE` cannot do exits with an error, never with a result
/// that ignores the request or holds a non-finite number.
#[test]
fn prestress_and_libre_refusals() {
    let cable = |end: &str, mesh: &str| {
        format!(
            "OPTI ECHO 0 DIME 2 MODE PLAN CONT ELEM SEG2 ;\nA = 0. 0. ; B = {end} ; L = {mesh} ;\n\
             MO = MODE L MECANIQUE ELASTIQUE BARR ; MA = MATE MO YOUN 2.E11 SECT 1.E-3 ;\n"
        )
    };
    let straight = cable("10. 0.", "DROI 5 A B");
    let point = cable("0. 0.", "MANU SEG2 A B");
    let libre = "OPTI ECHO 0 DIME 2 MODE PLAN CONT ELEM SEG2 ;
O = 0. 0. ; P = 1. 0. ; L = DROI 1 O P ; MO = MODE L MECANIQUE ELASTIQUE BARR ;
TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MATE MO YOUN 1.E6 NU 0. SECT 1. ;
TAB.BLOCAGES_MECANIQUES = (BLOQ DEPL O) ET (BLOQ UY P) ; TAB.TEMPS_CALCULES = PROG 1. ;
TAB.GRANDS_DEPLACEMENTS = VRAI ;
TAB.CHARGEMENT = CHAR 'MECA' (FORC FX 1.E5 P) (EVOL MANU (PROG 0. 1.) (PROG 0. 1.)) 'LIBRE' ;
PASAPAS TAB ;\n";
    for (name, source, part) in [
        ("libre_large", libre.to_owned(), "NON DISPONIBLE"),
        ("point_bare", format!("{point}P = PREC MO MA 1.E6 ;\n"), "longueur nulle"),
        ("point_table", format!("{point}T = TABL ; P = PREC MO MA 1.E6 T ;\n"), "longueur nulle"),
        (
            "phif",
            format!("{straight}T = TABL ; T.'PHIF' = 1.E308 ; T.'RH10' = 0. ; P = PREC MO MA 1.E6 T ;\n"),
            "exposant",
        ),
        ("overflow", format!("{straight}P = PREC MO MA 1.E308 ;\n"), "representables"),
        ("fprg", format!("{straight}T = TABL ; P = PREC MO MA 2.E6 T ;\n"), "FPRG"),
        (
            "section",
            format!("{straight}Q = PREC MO MA 1.E6 ; M2 = MATE MO SECT 2.E-3 ; P = PREC MO M2 0. Q ;\n"),
            "PRE0 ne va pas",
        ),
    ] {
        let file = program(&format!("{name}.dgibi"), format!("{source}FIN ;\n").as_bytes());
        let out = gibiane(&[&file, "--json-summary"]);
        let stdout = text(&out.stdout);
        assert_eq!(out.status.code(), Some(1), "{name}: {stdout}");
        assert!(stdout.contains(part), "{name}: {stdout}");
    }
}

/// `P{i}` points, then `S`, the elements of kind `kind` on them.
fn envelope_program(points: &[[f64; 3]], kind: &str, elements: &[Vec<usize>]) -> String {
    let mut source = "OPTI ECHO 0 DIME 3 ;\n".to_owned();
    for (i, p) in points.iter().enumerate() {
        source += &format!("P{i} = {:.6} {:.6} {:.6} ;\n", p[0], p[1], p[2]);
    }
    for (k, element) in elements.iter().enumerate() {
        let nodes: Vec<String> = element.iter().map(|i| format!("P{i}")).collect();
        source += &format!("E = MANU '{kind}' {} ;\n", nodes.join(" "));
        source += if k == 0 { "S = E ;\n" } else { "S = S ET E ;\n" };
    }
    source
}

/// `VOLU` of `S`, to be refused or to give the volume of `S`.
fn volu(name: &str, source: &str, elem: &str, sound: bool) {
    let source =
        format!("{source} OPTI ELEM {elem} ; W = VOLU S ; MW = MESU W ; MS = MESU S 'VOLU' ;\nFIN ;\n");
    let out = gibiane(&[&program(name, source.as_bytes()), "--json-summary"]);
    let stdout = text(&out.stdout);
    if sound {
        assert!(out.status.success(), "{name}: {stdout}");
        assert!((scalar(&stdout, "MW") / scalar(&stdout, "MS") - 1.0).abs() < 1e-12, "{name}: {stdout}");
    } else {
        assert_eq!(out.status.code(), Some(1), "{name}: {stdout}");
        assert!(stdout.contains("MAILLAGE"), "{name}: {stdout}");
    }
}

#[test]
fn volu_judges_warped_quadrangles_far_from_the_origin() {
    let quads = [0, 3, 2, 1, 4, 5, 6, 7, 0, 1, 5, 4, 1, 2, 6, 5, 2, 3, 7, 6, 3, 0, 4, 7];
    let quads: Vec<Vec<usize>> = quads.chunks(4).map(<[usize]>::to_vec).collect();
    let cube = |top: f64, shift: [f64; 3]| -> Vec<[f64; 3]> {
        (0..8)
            .map(|i| {
                let z = if i == 6 { top } else { f64::from(i / 4) };
                [f64::from((i + 1) / 2 % 2) + shift[0], f64::from(i / 2 % 2) + shift[1], z + shift[2]]
            })
            .collect()
    };
    for (k, shift) in [[0.0; 3], [1e6, 0.0, 0.0], [1e14, 0.0, 0.0], [1e14; 3]].into_iter().enumerate() {
        let source = envelope_program(&cube(1.5, shift), "QUA4", &quads);
        for elem in ["TET4", "TE10"] {
            volu(&format!("warped_{k}_{elem}.dgibi"), &source, elem, false);
        }
    }
    let source = envelope_program(&cube(1.0, [1e6, 0.0, 0.0]), "QUA4", &quads);
    volu("planar_far.dgibi", &source, "TET4", true);
}

/// A U of two walls 2 high around a slot 0.125 wide, in TRI6; the middles of one
/// diagonal on each wall of the slot are moved `bulge` towards the other one.
fn u_block(bulge: f64, shift: f64) -> String {
    let cells = [[0, 0], [1, 0], [2, 0], [0, 1], [2, 1]];
    let mut points: Vec<[f64; 3]> = Vec::new();
    let mut point = |p: [f64; 3]| {
        points.iter().position(|&q| q == p).unwrap_or_else(|| {
            points.push(p);
            points.len() - 1
        })
    };
    let mut elements = Vec::new();
    for [i, j] in cells {
        let x = [0.0, 1.0, 1.125, 2.125];
        let (low, high) = ([x[i], j as f64, 0.0], [x[i + 1], (j + 1) as f64, 2.0]);
        for axis in 0..3 {
            for side in 0..2 {
                let mut next = [i as i32, j as i32, 0];
                next[axis] += 2 * side - 1;
                if next[2] == 0 && cells.contains(&[next[0] as usize, next[1] as usize]) {
                    continue;
                }
                let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
                let corner = |du: bool, dv: bool| {
                    let mut p = low;
                    p[axis] = if side == 1 { high[axis] } else { low[axis] };
                    p[u] = if du { high[u] } else { low[u] };
                    p[v] = if dv { high[v] } else { low[v] };
                    p
                };
                let [a, b, c, d] =
                    [corner(false, false), corner(true, false), corner(true, true), corner(false, true)];
                for t in [[a, b, c], [a, c, d]] {
                    let mut nodes = Vec::new();
                    for k in 0..3 {
                        let (p, q) = (t[k], t[(k + 1) % 3]);
                        let mut middle = [0, 1, 2].map(|d| 0.5 * (p[d] + q[d]));
                        // A diagonal of a wall of the slot, above the bottom of the U.
                        if p[0] == q[0] && p[1] != q[1] && p[2] != q[2] && middle[1] == 1.5 {
                            if middle[0] == 1.0 {
                                middle[0] += bulge;
                            } else if middle[0] == 1.125 {
                                middle[0] -= bulge;
                            }
                        }
                        nodes.extend([point(p), point(middle)]);
                    }
                    elements.push(nodes);
                }
            }
        }
    }
    let points: Vec<[f64; 3]> = points.iter().map(|p| [p[0] + shift, p[1], p[2]]).collect();
    envelope_program(&points, "TRI6", &elements)
}

#[test]
fn volu_refuses_curved_walls_that_cross() {
    for (k, shift) in [0.0, 1e6, 1e14].into_iter().enumerate() {
        volu(&format!("u_crossing_{k}.dgibi"), &u_block(0.075, shift), "TE10", false);
        volu(&format!("u_apart_{k}.dgibi"), &u_block(0.05, shift), "TE10", true);
    }
}

/// A `COQ2` cantilever, its stiffness reduced to its mesh and a `DEFO` that
/// carries two `VECTEUR`, run by the command.
#[test]
fn reduced_stiffnesses_and_vectors_of_shapes() {
    let source = b"OPTI ECHO 0 ; OPTI DIME 2 ELEM SEG2 MODE PLAN CONT ;
A = 0. 0. ; B = 1. 0. ; C = 2. 0. ; L1 = DROI 2 A B ; L2 = DROI 2 B C ; L = L1 ET L2 ;
MO = MODE L MECANIQUE ELASTIQUE COQ2 ; MA = MATE MO YOUN 2.E11 NU 0.3 EPAI 0.5 ;
K = (RIGI MO MA) ET (BLOQ UX UY RZ A) ; R = REDU K L1 ;
U = RESO R (FORC FY 2. B) ; W = EXTR U UY B ;
F = MANU CHPO L1 2 'FX' 1. 'FY' 2. ; V = (VECT F 0.1 FX FY ROUG) ET (VECT F 0.2 FX FY BLEU) ;
D = DEFO L1 U 1. V VERT ; N = DIME V ; KIND = TYPE R ; TRAC (D ET (DEFO L1 U 0.)) ;
FIN ;\n";
    let out = gibiane(&[&program("wave17b.dgibi", source), "--json-summary"]);
    let json = text(&out.stdout);
    assert!(out.status.success(), "{json}");
    // P L^3 / (3 E I) over the part that is kept: a thin shell.
    let exact = 2.0 / (3.0 * 2e11 * 0.125 / 12.0);
    assert!((scalar_of(&json, "W") / exact - 1.0).abs() < 1e-9, "{json}");
    assert_eq!(scalar_of(&json, "N"), 2.0);
    assert!(json.contains("\"KIND\":\"RIGIDITE"), "{json}");
}

/// A bar of unit length and modulus 1000 whose end moves by `strain` at time 1
/// and stays there until time 2. `S1` and `S2` are its stresses.
fn viscoplastic_bar(name: &str, law: &str, material: &str, strain: &str, outputs: &str) -> String {
    let source = format!(
        "OPTI ECHO 0 ; OPTI DIME 3 ELEM SEG2 ; P0 = 0. 0. 0. ; P1 = 1. 0. 0. ; V = DROI 1 P0 P1 ;
MO = MODE V MECANIQUE ELASTIQUE ISOTROPE VISCOPLASTIQUE {law} BARR ;
MA = MATE MO YOUN 1000. NU 0.3 {material} SECT 1. ; CB = BLOQ UX P1 ;
TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ;
TAB.BLOCAGES_MECANIQUES = (BLOQ UX P0) ET (BLOQ UY V) ET (BLOQ UZ V) ET CB ;
TAB.CHARGEMENT = CHAR DIMP (DEPI CB {strain}) (EVOL MANU (PROG 0. 1. 2.) (PROG 0. 1. 1.)) ;
TAB.TEMPS_CALCULES = PROG 0. 1. 2. ; TAB.PRECISION = 1.E-12 ; PASAPAS TAB ;
S1 = MAXI (EXCO (TAB.CONTRAINTES.1) EFFX) ; S2 = MAXI (EXCO (TAB.CONTRAINTES.2) EFFX) ;
VI = TAB.VARIABLES_INTERNES.2 ; {outputs}
FIN ;\n"
    );
    let out = gibiane(&[&program(name, source.as_bytes()), "--json-summary"]);
    let json = text(&out.stdout);
    assert!(out.status.success(), "{json}");
    json
}

fn number(json: &str, name: &str) -> f64 {
    let rest = json.split_once(&format!("\"{name}\":")).unwrap_or_else(|| panic!("{name} in {json}")).1;
    rest[..rest.find([',', '}']).unwrap()].parse().unwrap()
}

#[test]
fn chaboche_takes_the_smallest_and_largest_hardening_rates() {
    let outputs = "P = MAXI (EXCO VI EPSE) ; Q = MAXI (EXCO VI QQ) ;";
    for b in ["0.", "1.E-310"] {
        let material = format!("SIGY 1. K 2. N 1. A 0. C 0. B {b} Q 1.");
        let json = viscoplastic_bar("chaboche_b.dgibi", "CHABOCHE", &material, "0.01", outputs);
        let over = 2.0 / 1002.0;
        assert!((number(&json, "S1") - 1.0 - 9.0 * over).abs() < 1e-11, "{b}: {json}");
        assert!((number(&json, "S2") - 1.0 - 9.0 * over * over).abs() < 1e-11, "{b}: {json}");
        assert!((number(&json, "Q") / number(&json, "P") - 1.0).abs() < 1e-12, "{b}: {json}");
    }
    for c in ["1.E19", "1.E308"] {
        let material = format!("SIGY 1. K 2. N 1. A 2. C {c} B 0. Q 0.");
        let outputs = format!("X = 2. * ({c} * (MAXI (EXCO VI ASS))) ;");
        let json = viscoplastic_bar("chaboche_c.dgibi", "CHABOCHE", &material, "0.01", &outputs);
        let over = 2.0 / 1002.0;
        assert!((number(&json, "X") - 2.0).abs() < 1e-12, "{c}: {json}");
        assert!((number(&json, "S1") - 3.0 - 7.0 * over).abs() < 1e-11, "{c}: {json}");
        assert!((number(&json, "S2") - 3.0 - 7.0 * over * over).abs() < 1e-11, "{c}: {json}");
    }
}

/// Steps that start from rest without a threshold, for exponents on both sides of 1.
#[test]
fn viscoplastic_bars_leave_rest_without_a_threshold() {
    let slope = 1.0 / (1e-3 + 1.0 / 20.0);
    for (law, more) in [("PARFAIT", ""), ("CHABOCHE", "A 0. C 0. B 0. Q 0.")] {
        for (n, strain) in [("1.", 1e-6f64), ("1.", -1e-6), ("3.", 1e-2), ("0.5", 1e-2)] {
            let material = format!("SIGY 0. K 20. N {n} {more}");
            let json = viscoplastic_bar("at_rest.dgibi", law, &material, &format!("({strain:?})"), "");
            let (s, power) = (number(&json, "S1"), n.parse::<f64>().unwrap());
            // Backward Euler from rest: `s / E + (s / K)^N = strain`.
            let gap = s.abs() / 1000.0 + (s.abs() / 20.0).powf(power) - strain.abs();
            assert!(gap.abs() < 1e-9 * strain.abs(), "{law} {n} {strain}: {json}");
            if n == "1." {
                assert!((s / strain - slope).abs() < 1e-8, "{law} {strain}: {json}");
            }
        }
    }
}

/// A part of unit size and modulus 1000, free to contract, whose length follows
/// `history` times `strain` at times 1, 2... `S1` and `S2` are the least and
/// greatest axial stresses at time 1.
fn viscoplastic_part(mode: &str, law: &str, material: &str, strain: f64, history: &str) -> String {
    let flat = |mode: &str, x: &str, y: &str, cells: usize| {
        format!(
            "OPTI DIME 2 ELEM QUA4 MODE {mode} ; P0 = 0. 0. ; P1 = 1. 0. ; L = DROI {cells} P0 P1 ;
V = L TRAN {cells} (0. 1.) ; CB = BLOQ {y} (COTE 3 V) ; BL = (BLOQ {y} L) ET (BLOQ {x} P0) ET CB ;"
        )
    };
    let block = |cells: [usize; 3], more: &str| {
        format!(
            "OPTI DIME 3 ELEM CUB8 ; P0 = 0. 0. 0. ; P1 = 1. 0. 0. ; L = DROI {} P0 P1 ;
S = L TRAN {} (0. 1. 0.) ; V = S VOLU TRAN {} (0. 0. 1.) ; T = FACE 2 V ; CB = BLOQ UZ T ;
BL = (BLOQ UZ S) ET (BLOQ UX P0) ET (BLOQ UY L) ET CB{more} ;",
            cells[0], cells[1], cells[2]
        )
    };
    let (part, options, component) = match mode {
        "AXIS" => (flat("AXIS", "UR", "UZ", 2), "", "SMZZ"),
        "PLAN DEFO" | "PLAN CONT" => (flat(mode, "UX", "UY", 2), "", "SMYY"),
        "PLAN CONT FINE" => (flat("PLAN CONT", "UX", "UY", 8), "", "SMYY"),
        "3D" => (block([1, 1, 1], ""), "", "SMZZ"),
        "3D HELD" => (block([3, 2, 3], " ET (BLOQ UX S) ET (BLOQ UX T)"), "", "SMZZ"),
        _ => (
            "OPTI DIME 3 ELEM SEG2 ; P0 = 0. 0. 0. ; P1 = 1. 0. 0. ; V = DROI 1 P0 P1 ;
CB = BLOQ UX P1 ; BL = (BLOQ UX P0) ET (BLOQ UY V) ET (BLOQ UZ V) ET CB ;"
                .to_owned(),
            "BARR",
            "EFFX",
        ),
    };
    let section = if options.is_empty() { "" } else { "SECT 1." };
    let times: String = (1..=history.split_whitespace().count()).map(|i| format!(" {i}.")).collect();
    let source = format!(
        "OPTI ECHO 0 ; {part}
MO = MODE V MECANIQUE ELASTIQUE ISOTROPE VISCOPLASTIQUE {law} {options} ;
TAB = TABL ; TAB.MODELE = MO ; TAB.BLOCAGES_MECANIQUES = BL ;
TAB.CARACTERISTIQUES = MATE MO YOUN 1000. NU 0.3 {material} {section} ;
TAB.CHARGEMENT = CHAR DIMP (DEPI CB ({strain:?})) (EVOL MANU (PROG 0.{times}) (PROG 0. {history})) ;
TAB.TEMPS_CALCULES = PROG 0.{times} ; PASAPAS TAB ;
F = EXCO (TAB.CONTRAINTES.1) {component} ; S1 = MINI F ; S2 = MAXI F ;
FIN ;\n"
    );
    let name = format!("viscoplastic_part_{}.dgibi", mode.replace(' ', "_"));
    let out = gibiane(&[&program(&name, source.as_bytes()), "--json-summary"]);
    let json = text(&out.stdout);
    assert!(out.status.success(), "{mode} {law} {material} {strain}: {json}");
    json
}

/// Below `N = 1` and without a threshold nearly all the elastic stress relaxes in
/// a step: what is left may be less than the rounding of the forces.
#[test]
fn viscoplastic_parts_relax_to_nearly_nothing() {
    for mode in ["AXIS", "3D", "PLAN DEFO", "PLAN CONT", "BARR"] {
        for (law, more) in [("PARFAIT", ""), ("CHABOCHE", "A 0. C 0. B 0. Q 0.")] {
            for n in [0.25, 0.5, 0.1] {
                for strain in [1e-3f64, -1e-3] {
                    let material = format!("SIGY 0. K 20. N {n:?} {more}");
                    let json = viscoplastic_part(mode, law, &material, strain, "1.");
                    // The elastic strain left is negligible, and the flow keeps the
                    // volume: in plane strain it is a pure shear.
                    let turned = if mode == "PLAN DEFO" { 2.0 / 3f64.sqrt() } else { 1.0 };
                    let wanted = strain.signum() * turned * 20.0 * (turned * strain.abs()).powf(1.0 / n);
                    for name in ["S1", "S2"] {
                        let s = number(&json, name);
                        let within = 1e-4 * wanted.abs() + 4e-14 * 1000.0 * strain.abs();
                        assert!((s - wanted).abs() < within, "{mode} {law} {n} {strain}: {s:e} {wanted:e}");
                    }
                }
            }
        }
    }
}

/// On a finer mesh the tangent left is only rounding, and no solve notices it.
#[test]
fn fine_viscoplastic_plates_relax_to_nothing() {
    for (law, more) in [("PARFAIT", ""), ("CHABOCHE", "A 0. C 0. B 0. Q 0.")] {
        let material = format!("SIGY 0. K 20. N 0.1 {more}");
        let json = viscoplastic_part("PLAN CONT FINE", law, &material, 1e-3, "1.");
        assert!(number(&json, "S1").abs() < 1e-13 && number(&json, "S2").abs() < 1e-13, "{json}");
    }
}

/// A block held at both ends, reloaded from a stress that has vanished: the
/// tangent is singular there, and tiny just after.
#[test]
fn viscoplastic_blocks_reload_from_no_stress() {
    for (law, more) in [("PARFAIT", ""), ("CHABOCHE", "A 0. C 0. B 0. Q 0.")] {
        for (n, strain) in [("0.25", 1e-3), ("0.1", -0.1)] {
            let material = format!("SIGY 0. K 20. N {n} {more}");
            viscoplastic_part("3D HELD", law, &material, strain, "1. 1. 0. -1. 0.5");
        }
    }
}

/// A part of unit size without a threshold, `K = 20` and `N = 0.25`, free to
/// contract. At times 1, 2... its base has moved along by `shifts` and its other
/// end is pulled by a stress `pull`. `S1`, `S2` and `D` are the least and greatest
/// axial stresses and the elongation at the last time.
fn pulled_part(mode: &str, law: &str, young: &str, shifts: &[f64], pull: f64) -> std::process::Output {
    let more = if law == "CHABOCHE" { "A 0. C 0. B 0. Q 0." } else { "" };
    let flat = |x: &str, y: &str| {
        format!(
            "OPTI DIME 2 ELEM QUA4 MODE {mode} ; P0 = 0. 0. ; P1 = 1. 0. ; L = DROI 1 P0 P1 ;
V = L TRAN 1 (0. 1.) ; T = COTE 3 V ; CB = BLOQ {y} L ; BL = CB ET (BLOQ {x} P0) ;"
        )
    };
    let (part, axis, stress) = match mode {
        "AXIS" => (flat("UR", "UZ"), "UZ", "SMZZ"),
        "PLAN DEFO" | "PLAN CONT" => (flat("UX", "UY"), "UY", "SMYY"),
        "3D" => (
            "OPTI DIME 3 ELEM CUB8 ; P0 = 0. 0. 0. ; P1 = 1. 0. 0. ; L = DROI 1 P0 P1 ;
S = L TRAN 1 (0. 1. 0.) ; V = S VOLU TRAN 1 (0. 0. 1.) ; T = FACE 2 V ; CB = BLOQ UZ S ;
BL = CB ET (BLOQ UX P0) ET (BLOQ UY L) ;"
                .to_owned(),
            "UZ",
            "SMZZ",
        ),
        _ => (
            "OPTI DIME 3 ELEM SEG2 ; P0 = 0. 0. 0. ; P1 = 1. 0. 0. ; V = DROI 1 P0 P1 ;
CB = BLOQ UX P0 ; BL = CB ET (BLOQ UY V) ET (BLOQ UZ V) ;"
                .to_owned(),
            "UX",
            "EFFX",
        ),
    };
    let (options, section, force) = if mode == "BARR" {
        ("BARR", "SECT 1.", format!("FORC FX ({pull:?}) P1"))
    } else {
        ("", "", format!("PRES MASS MO ({:?}) T", -pull))
    };
    let last = shifts.len();
    let times: String = (1..=last).map(|i| format!(" {i}.")).collect();
    let ones = " 1.".repeat(last);
    let moves: String = shifts.iter().map(|s| format!(" {s:?}")).collect();
    let source = format!(
        "OPTI ECHO 0 ; {part}
MO = MODE V MECANIQUE ELASTIQUE ISOTROPE VISCOPLASTIQUE {law} {options} ; FO = {force} ;
TAB = TABL ; TAB.MODELE = MO ; TAB.BLOCAGES_MECANIQUES = BL ;
TAB.CARACTERISTIQUES = MATE MO YOUN {young} NU 0.3 SIGY 0. K 20. N 0.25 {more} {section} ;
TAB.CHARGEMENT = (CHAR DIMP (DEPI CB 1.) (EVOL MANU (PROG 0.{times}) (PROG 0.{moves})))
ET (CHAR MECA FO (EVOL MANU (PROG 0.{times}) (PROG 0.{ones}))) ;
TAB.TEMPS_CALCULES = PROG 0.{times} ; PASAPAS TAB ;
F = EXCO (TAB.CONTRAINTES.{last}) {stress} ; S1 = MINI F ; S2 = MAXI F ;
U = EXCO (TAB.DEPLACEMENTS.{last}) {axis} ; TIP = MAXI U ; D = TIP - (MINI U) ;
FIN ;\n"
    );
    let name = format!("pulled_part_{}_{law}_{young}.dgibi", mode.replace(' ', "_"));
    gibiane(&[&program(&name, source.as_bytes()), "--json-summary"])
}

/// A tiny force on a part whose base moves: the shift is far larger than what the
/// force strains elastically, and must not hide it.
#[test]
fn tiny_forces_pull_shifted_viscoplastic_parts() {
    let pull = 1e-6f64;
    let check = |mode: &str, law: &str, young: &str, shifts: &[f64]| {
        let out = pulled_part(mode, law, young, shifts, pull);
        let json = text(&out.stdout);
        let what = format!("{mode} {law} {young} {shifts:?}: {json}");
        assert!(out.status.success(), "{what}");
        for name in ["S1", "S2"] {
            assert!((number(&json, name) / pull - 1.0).abs() < 2e-6, "{what}");
        }
        // The flow keeps the volume: in plane strain it is a pure shear.
        let turned = if mode == "PLAN DEFO" { 2.0 / 3f64.sqrt() } else { 1.0 };
        let steps = shifts.len() as f64;
        let wanted =
            steps * (pull / turned / 20.0).powf(0.25) / turned + pull / young.parse::<f64>().unwrap();
        assert!((number(&json, "D") / wanted - 1.0).abs() < 1e-6, "{wanted}: {what}");
        number(&json, "TIP")
    };
    for law in ["PARFAIT", "CHABOCHE"] {
        let tip = check("BARR", law, "1.E12", &[0.001]);
        assert!((tip - 0.01595348781).abs() < 1e-8, "{law}: {tip}");
        for mode in ["BARR", "PLAN CONT"] {
            for shift in [0.0, 0.001, 1.0, 1000.0, 1e6] {
                check(mode, law, "1.E12", &[shift]);
            }
            // Strained first, then shifted.
            check(mode, law, "1.E12", &[0.0, 1000.0]);
        }
        for mode in ["PLAN DEFO", "AXIS", "3D"] {
            for shift in [0.0, 0.001, 1.0] {
                check(mode, law, "1000.", &[shift]);
            }
            check(mode, law, "1000.", &[0.0, 1.0]);
        }
    }
}

/// Where the pressure is only known to `E` times the rounding of the displacements,
/// more than the force itself, no balance can be checked: none is claimed.
#[test]
fn forces_below_the_rounding_of_the_pressure_are_refused() {
    for law in ["PARFAIT", "CHABOCHE"] {
        for mode in ["PLAN DEFO", "AXIS", "3D"] {
            for shift in [0.001, 1.0, 1000.0, 1e6] {
                let out = pulled_part(mode, law, "1.E12", &[shift], 1e-6);
                let json = text(&out.stdout);
                let refused = !out.status.success() && json.contains("pas de convergence");
                assert!(refused, "{mode} {law} {shift}: {json}");
            }
        }
    }
}

/// `neg_chaboche` and `neg_fluage_norton` once expected a refusal; their archived bytes
/// now have to run.
#[test]
fn the_former_refusals_of_chaboche_and_norton_run() {
    let corpus = concat!(env!("CARGO_MANIFEST_DIR"), "/../../corpus/viscoelasticity/");
    let manifest = std::fs::read_to_string(format!("{corpus}manifest.json")).unwrap();
    assert_eq!(manifest.matches("\"sha256\":").count(), 68);
    assert_eq!(manifest.matches("\"expected_acceptance\": true").count(), 2);
    for (name, digest) in [
        ("neg_chaboche", "fa0f2466e2c4cf8b89da3930090147d4c018c32d6a303b6a0993d44816fd22fb"),
        ("neg_fluage_norton", "e5072142d1480519e69ae727492e4d6f6dd1095831cb40c913418bc68dba864c"),
    ] {
        let out = gibiane(&[&format!("{corpus}{name}.dgibi")]);
        assert!(out.status.success() && text(&out.stdout).contains("GBM_END"), "{name}");
        let case = manifest.split_once(&format!("\"id\": \"{name}\"")).unwrap().1;
        let case = case.split_once("\"id\"").unwrap().0;
        assert!(case.contains(digest) && case.contains("\"expected_acceptance\": true"), "{name}");
    }
}

/// A uniform potential, however large, drives nothing: the profile is that of `COND`
/// alone, and the matrix stays symmetric for the conjugate gradient.
#[test]
fn a_uniform_soret_potential_changes_nothing() {
    let plane = "V = (DROI 6 A B) TRAN 2 (0. 0.5) ; LEFT = POIN V DROI A (0. 0.5) 1.E-6 ;
        RIGHT = POIN V DROI B (2. 0.5) 1.E-6 ;";
    let solid = "V = ((DROI 2 A B) TRAN 2 (0. 0.5 0.)) VOLU 2 TRAN (0. 0. 1.) ;
        LEFT = POIN V PLAN A (0. 1. 0.) (0. 0. 1.) 1.E-6 ;
        RIGHT = POIN V PLAN B (2. 1. 0.) (2. 0. 1.) 1.E-6 ;";
    for (elem, dim) in
        [("TRI3", 2), ("QUA4", 2), ("TRI6", 2), ("QUA8", 2), ("CUB8", 3), ("TE10", 3), ("CU20", 3)]
    {
        let (z, mesh) = if dim == 2 { ("", plane) } else { ("0.", solid) };
        for (at, level) in ["1.", "1.E16", "-3.7E12"].iter().enumerate() {
            for (solve, how) in [("RESO", ""), ("KRES", "'CG'")] {
                let source = format!(
                    "OPTI ECHO 0 ; OPTI DIME {dim} ELEM {elem} ; A = 0. 0. {z} ; B = 2. 0. {z} ;
{mesh}
MO = MODE V DIFFUSION FICK ; MA = MATE MO 'KD' 0.7 ;
H = NOMC 'H' ((0. * (COOR 1 V)) + ({level})) ;
KT = (COND MO MA) ET (SORET MO MA (MANU CHML MO 'K' 2.) H) ;
C1 = BLOQ 'CO' LEFT ; C2 = BLOQ 'CO' RIGHT ;
C = {solve} (KT ET C1 ET C2) ((DEPI C1 1.) ET (DEPI C2 4.)) {how} ;
MID = EXTR C 'CO' (POIN V PROC (1. 0. {z})) ;
R1 = MAXI (RESU (EXCO (REAC C1 C) 'QCO')) ; R2 = MAXI (RESU (EXCO (REAC C2 C) 'QCO')) ;
FIN ;
"
                );
                let out = succeeds(&program(&format!("soret_{elem}_{solve}_{at}.dgibi"), source.as_bytes()));
                // `D (4 - 1) / 2` through a section of 0.5.
                for (name, expected) in [("MID", 2.5), ("R1", -0.525), ("R2", 0.525)] {
                    let got = scalar(&out, name);
                    assert!((got - expected).abs() < 1e-11, "{elem} {solve} {level} {name}: {got}");
                }
            }
        }
    }
}

/// Potentials whose differences overflow still give their finite matrix.
#[test]
fn a_soret_potential_wider_than_the_reals_is_accepted() {
    let run = |name: &str, level: &str, k: &str| {
        let source = format!(
            "OPTI ECHO 0 ; OPTI DIME 2 ELEM QUA4 MODE PLAN DEFO ;
V = (DROI 1 (0. 0.) (10. 0.)) TRAN 1 (0. 10.) ;
MO = MODE V DIFFUSION FICK ; MA = MATE MO 'KD' 0.7 ;
H = NOMC 'H' (((COOR 1 V) - 5.) * {level}) ;
S = SORET MO MA (MANU CHML MO 'K' {k}) H ;
CL = BLOQ 'CO' (POIN V DROI (0. 0.) (0. 10.) 1.E-6) ;
C = RESO ((COND MO MA) ET S ET CL) (DEPI CL 1.) ;
FAR = EXTR C 'CO' (POIN V PROC (10. 0.)) ;
FIN ;
"
        );
        gibiane(&[&program(name, source.as_bytes()), "--json-summary"])
    };
    // `q = K H' h / 2` is 10 throughout, the far value `(1 - q) / (1 + q)`.
    for (name, level, k) in [
        ("soret_unit.dgibi", "2.", "1."),
        ("soret_huge.dgibi", "2.E307", "1.E-307"),
        ("soret_tiny.dgibi", "2.E-308", "1.E308"),
        ("soret_flat.dgibi", "0.", "1.E308"),
    ] {
        let out = run(name, level, k);
        let stdout = text(&out.stdout);
        assert!(out.status.success(), "{stdout}");
        let expected = if level == "0." { 1.0 } else { -9.0 / 11.0 };
        let got = scalar(&stdout, "FAR");
        assert!((got - expected).abs() < 1e-12, "{name}: {got}");
    }
    let out = run("soret_beyond.dgibi", "2.E307", "1.E10");
    let stdout = text(&out.stdout);
    assert!(!out.status.success() && stdout.contains("depasse le plus grand reel"), "{stdout}");
}

#[test]
fn homothety_arc_symmetry_positions_integrals_and_products_from_the_command_line() {
    let source = b"OPTI ECHO 0 ; OPTI DIME 2 ELEM SEG2 ;
O = 0. 0. ; A = 1. 0. ; B = 0. 1. ; C = -1. 0. ;
L = CER3 8 A B C ; M = L HOMO 2. O ; LEN = (MESU M) / (MESU L) ;
S = SYMT 'DEPL' O A M 1.E-6 ; KIND = TYPE S ;
IJ = POSI 9 'DANS' (LECT 4 9) ;
AREA = INTG (EVOL 'MANU' (PROG 0. 2.) (PROG 0. 4.)) ;
K = RIGI UX 3. A ; F = K * (MANU CHPO A 1 'UX' 2.) ; FA = EXTR F 'FX' A ;
FIN ;\n";
    let out = gibiane(&[&program("wave19b.dgibi", source), "--json-summary"]);
    assert!(out.status.success(), "{}", text(&out.stdout));
    let json = text(&out.stdout);
    for value in ["\"LEN\":2e0", "\"KIND\":\"RIGIDITE\"", "\"IJ\":2", "\"AREA\":4e0", "\"FA\":6e0"] {
        assert!(json.contains(value), "{value} in {json}");
    }
    let bad = program("wave19b_bad.dgibi", b"OPTI DIME 2 ELEM SEG2 ; X = CER3 4 (0. 0.) (1. 0.) (2. 0.) ;\n");
    let out = gibiane(&[&bad, "--json-summary"]);
    assert!(!out.status.success());
    assert!(text(&out.stdout).contains("CER3"), "{}", text(&out.stdout));
}

/// Results that rounding, overflow or trimming used to change without a word.
#[test]
fn wave_19b_digits_from_the_command_line() {
    let source = b"OPTI ECHO 0 ; OPTI DIME 2 ELEM SEG2 ;
R1 = INTG (EVOL 'MANU' (PROG 0. 1. 2.) (PROG 1.E16 1. -1.E16)) ;
R2 = INTG (EVOL 'MANU' (PROG 0. 4.) (PROG -1.E308 4.E307)) 'ABS' ;
R3 = INTG (EVOL 'MANU' (PROG 0. 5.E-324) (PROG -1.E308 1.E308)) 'ABS' ;
P = 1.E12 1. ; R4 = TYPE (SYMT 'DEPL' (0. 0.) P P 0.01) ;
R5 = COOR 1 ((0.00001 0.) HOMO 1. (1.E12 0.)) ;
L = CER3 4 (0. 0.) (1. 3.E-9) (2. 0.) ; R6 = MAXI (COOR 2 L) ; R7 = MINI (COOR 2 L) ;
R8 = POSI 'a ' 'DANS' 'ab a b' ; R9 = POSI ' ' 'DANS' 'a b' ;
A = 0. 0. ; L = MANU SEG2 A (1. 0.) ;
K = MANU RIGI L (MOTS UX) 'QUEL' (PROG 1.E-162 1.E-162 1.E-162 1.E-162) ;
R10 = EXTR (K * (MANU CHPO L 1 'UX' 2.E-162)) 'FX' A ;
R11 = INTG (EVOL 'MANU' (PROG 0. PAS 1. 18. 0.) (PROG 1.E100 -2.E100 1.E100 -2.E100 1.E100 -2.E100
 1.E100 -2.E100 1.E100 -2.E100 1.E100 -2.E100 1.E100 -2.E100 1.E100 -2.E100 1.E100 -2.E100 1.E100 -2.E100)) 'ABS' ;
L = CER3 4 (0. 0.) (1.E30 1.E-300) (2.E30 0.) ; R12 = MAXI (COOR 2 L) ;
M = CERC 4 'PASS' (0. 0.) (1.E30 1.E-300) (2.E30 0.) ; R13 = MAXI (COOR 2 M) ;
FIN ;\n";
    let out = gibiane(&[&program("wave19b_digits.dgibi", source), "--json-summary"]);
    assert!(out.status.success(), "{}", text(&out.stdout));
    let json = text(&out.stdout);
    for value in [
        "\"R1\":1e0",
        "\"R2\":1.6571428571428572e308",
        "\"R3\":2.4703282292062327e-16",
        "\"R4\":\"RIGIDITE\"",
        "\"R5\":1e-5",
        "\"R6\":3e-9",
        "\"R7\":0e0",
        "\"R8\":4",
        "\"R9\":2",
        "\"R10\":5e-324",
        "\"R11\":0e0",
        "\"R12\":1e-300",
        "\"R13\":1e-300",
    ] {
        assert!(json.contains(value), "{value} in {json}");
    }
    let off = b"OPTI DIME 2 ELEM SEG2 ; K = SYMT 'DEPL' (0. 0.) (1.E12 1.) (1.E12 0.) 0.01 ;\n";
    let out = gibiane(&[&program("wave19b_off.dgibi", off), "--json-summary"]);
    assert!(!out.status.success());
    assert!(text(&out.stdout).contains("aucun noeud"), "{}", text(&out.stdout));
}

#[test]
fn integer_overflow_and_repeated_unknown_names_are_refused() {
    for (name, source) in [
        ("enti_mot.dgibi", "X = ENTI '-9223372036854775809' ;"),
        ("enti_listmots.dgibi", "L = ENTI (MOTS '-9223372036854775809') ;"),
        ("inco_twice.dgibi", "OPTI INCO (MOTS 'CA' 'CA') (MOTS 'QA' 'QB') ;"),
    ] {
        let out = gibiane(&[&program(name, source.as_bytes()), "--json-summary"]);
        let json = text(&out.stdout);
        assert_eq!(out.status.code(), Some(1), "{json}");
        assert!(json.contains("\"kind\":\"VALEUR\""), "{json}");
    }
}

#[test]
fn a_tiny_plastic_strain_increment_is_accepted() {
    let source = b"C = EVOL MANU 'E' (PROG 0. 0.015625 0.01562500000001) 'S' (PROG 0. 1. 1.) ;
H Y = ECRO 'HPP' C ;\n";
    let out = gibiane(&[&program("ecro_tiny.dgibi", source), "--json-summary"]);
    let json = text(&out.stdout);
    assert!(out.status.success() && json.contains("\"Y\":6.4e1"), "{json}");
}

#[test]
fn hardening_curves_at_both_ends_of_the_range_are_converted() {
    let run = |name: &str, first: &str, last: &str, stress: &str| {
        let source = format!(
            "C = EVOL MANU 'E' (PROG 0. {first} {last}) 'S' (PROG 0. {first} {stress}) ;
H Y = ECRO 'HPP' C ; X = EXTR H 'ABSC' ; X1 = EXTR X 1 ; X2 = EXTR X 2 ; R = X2 / {first} ;\n"
        );
        let out = gibiane(&[&program(name, source.as_bytes()), "--json-summary"]);
        (out.status.code(), text(&out.stdout))
    };
    for (name, first, last, stress) in [
        ("ecro_large.dgibi", "1.e307", "1.e308", "9.e307"),
        ("ecro_small.dgibi", "1.e-308", "1.e-307", "9.e-308"),
    ] {
        let (code, json) = run(name, first, last, stress);
        assert!(code == Some(0) && json.contains("\"Y\":1e0") && json.contains("\"X1\":0e0"), "{json}");
        let ratio = json.split_once("\"R\":").unwrap().1;
        let ratio: f64 = ratio[..ratio.find([',', '}']).unwrap()].parse().unwrap();
        assert!((ratio - 1.0).abs() < 1e-14, "{json}");
        // Without plasticity.
        let (code, json) = run(name, first, last, last);
        assert!(code == Some(1) && json.contains("la deformation plastique ne croit pas"), "{json}");
    }
}

#[test]
fn pave_refuses_five_quarter_turns_and_takes_three() {
    for (elem, line) in [("QUA4", "SEG2"), ("QUA8", "SEG3")] {
        for turns in [3, 5] {
            // Each rim goes round a quarter turn at a time.
            let rim = |name: &str, from: &str, to: &str, centre: &str| {
                let (mut out, mut previous, mut arcs) = (String::new(), from.to_owned(), Vec::new());
                for k in 1..=turns {
                    // The last point is the corner of the box.
                    let next = if k == turns { to.to_owned() } else { format!("{from}{k}") };
                    if k < turns {
                        out += &format!("{next} = {from} TOUR {}. O Z ; ", 90 * k);
                    }
                    arcs.push(format!("(CERC 1 {previous} {centre} {next})"));
                    previous = next;
                }
                out + &format!("{name} = {} ; ", arcs.join(" ET "))
            };
            let angle = 90 * turns;
            let source = format!(
                "OPTI DIME 3 ELEM {line} ; O = 0. 0. 0. ; Z = 0. 0. 1. ;
A = 1. 0. 0. ; B = 2. 0. 0. ; E = 1. 0. 1. ; F = 2. 0. 1. ;
D = A TOUR {angle}. O Z ; C = B TOUR {angle}. O Z ; H = E TOUR {angle}. O Z ; G = F TOUR {angle}. O Z ;
AB = DROI 1 A B ; EF = DROI 1 E F ; DC = DROI 1 D C ; HG = DROI 1 H G ;
AE = DROI 1 A E ; BF = DROI 1 B F ; DH = DROI 1 D H ; CG = DROI 1 C G ;
{} {} {} {}
OPTI ELEM {elem} ;
S1 = DALL AB BC (INVE DC) (INVE AD) ; S2 = DALL EF FG (INVE HG) (INVE EH) ;
S3 = DALL AB BF (INVE EF) (INVE AE) ; S4 = DALL (INVE DC) DH HG (INVE CG) ;
S5 = DALL AE EH (INVE DH) (INVE AD) ; S6 = DALL BC CG (INVE FG) (INVE BF) ;
V = PAVE S1 S2 S3 S4 S5 S6 ; N = NBEL V ;\n",
                rim("AD", "A", "D", "O"),
                rim("BC", "B", "C", "O"),
                rim("EH", "E", "H", "Z"),
                rim("FG", "F", "G", "Z"),
            );
            let out = gibiane(&[
                &program(&format!("ring_{elem}_{turns}.dgibi"), source.as_bytes()),
                "--json-summary",
            ]);
            let json = text(&out.stdout);
            if turns == 3 {
                assert!(out.status.success() && json.contains("\"N\":3"), "{json}");
            } else {
                assert_eq!(out.status.code(), Some(1), "{json}");
                assert!(json.contains("\"kind\":\"MAILLAGE\"") && json.contains("recouvrent"), "{json}");
            }
        }
    }
}

/// At T = 50, `E` = 150000 and `a` = 1.5e-5: the strain less the expansion,
/// 0.00975, splits into `s / E + p` on the second segment of `ECRO`, whose
/// plastic strains come from the cold traction curve: (0, 200), (0.0097, 260).
#[test]
fn a_heated_plate_follows_its_variable_material() {
    let programs = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/programs");
    let out = succeeds(programs.join("materiau_variable.dgibi").to_str().unwrap());
    let slope = 60.0 / 0.0097;
    let total = 0.0105 - 1.5e-5 * 50.0;
    let plastic = (total - 200.0 / 150000.0) / (1.0 + slope / 150000.0);
    let expected = 200.0 + slope * plastic;
    let got = scalar(&out, "SIG");
    assert!((got - expected).abs() < 1e-6 * expected, "{got} != {expected}");
}

#[test]
fn initial_temperatures_expand_and_steep_hardening_yields() {
    let programs = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/programs");
    let out = succeeds(programs.join("temperature_initiale_ecro_raide.dgibi").to_str().unwrap());
    for (name, expected) in [("U", 0.00204), ("S1", 2.5), ("S2", 3.0)] {
        let got = scalar(&out, name);
        assert!((got - expected).abs() < 1e-9 * expected, "{name}: {got} != {expected}");
    }
}

/// The same program with a curve that ends near the largest double, `H = 1`:
/// `s = (E 0.002 + E e) / (E + 1)`.
#[test]
fn hardening_curves_up_to_the_largest_double_yield() {
    let source = include_str!("programs/temperature_initiale_ecro_raide.dgibi")
        .replace("1.E-310", "1.E308")
        .replace("PROG 2. 3.", "PROG 0.002 1.E308");
    for young in [1.0, 1000.0] {
        let source = source.replace("MATE MO 'YOUN' 1000.", &format!("MATE MO 'YOUN' {young:.1}"));
        let out = succeeds(&program(&format!("ecro_immense_{young}.dgibi"), source.as_bytes()));
        for (name, strain) in [("S1", 0.0025), ("S2", 0.02)] {
            let got = scalar(&out, name);
            let expected = young * (0.002 + strain) / (young + 1.0);
            assert!((got - expected).abs() < 1e-9 * expected, "E = {young}, {name}: {got} != {expected}");
        }
    }
}

#[test]
fn a_hardening_field_is_refused() {
    for name in ["ECRO", "TRAC"] {
        let source = format!(
            "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = DROI 1 A B ;
             MO = MODE L MECANIQUE ELASTIQUE PLASTIQUE ISOTROPE BARR ;
             MA = MATE MO 'YOUN' 1000. 'SECT' 1. '{name}' (MANU CHML MO 'X' 2.) 'SIGY' 5. ;"
        );
        let out = gibiane(&[&program(&format!("champ_{name}.dgibi"), source.as_bytes())]);
        let all = text(&out.stdout) + &text(&out.stderr);
        assert!(!out.status.success() && all.contains("attend une EVOLUTIO, pas MCHAML"), "{all}");
    }
}

/// Beam theory and Lame's cylinder: `BBAR` elements are right within what their mesh
/// allows where the standard ones lock.
#[test]
fn incompressible_elements_do_not_lock() {
    let programs = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/programs");
    let out = succeeds(programs.join("bbar_flexion_lame.dgibi").to_str().unwrap());
    let [bent, locked] = ["FBBAR", "FSTD"].map(|n| scalar(&out, n));
    assert!((bent - 1.0).abs() < 0.015 && locked < 0.2, "{bent} {locked}");
    let [lame, stiff] = ["LBBAR", "LSTD"].map(|n| scalar(&out, n));
    assert!(lame < 5e-4 && stiff > 0.5, "{lame} {stiff}");

    for (name, mode) in [("barre", "POUT 'BBAR'"), ("autre", "'ICT3'")] {
        let source = format!(
            "OPTI DIME 2 ELEM QUA4 MODE PLAN DEFO ; L = DROI 1 (0. 0.) (1. 0.) ; V = L TRAN 1 (0. 1.) ;
             MO = MODE {} MECANIQUE ELASTIQUE {mode} ;",
            if name == "barre" { "L" } else { "V" }
        );
        let out = gibiane(&[&program(&format!("bbar_{name}.dgibi"), source.as_bytes())]);
        let all = text(&out.stdout) + &text(&out.stderr);
        let kind = if name == "barre" { "NON DISPONIBLE" } else { "OPERANDE" };
        assert!(!out.status.success() && all.contains(kind), "{all}");
    }
}

#[test]
fn comp_repeats_the_steps_of_pasapas() {
    let programs = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/programs");
    let path = programs.join("comp_chaboche_bbar.dgibi");
    let out = succeeds(path.to_str().unwrap());
    assert!(scalar(&out, "ECART") < 1e-13 && scalar(&out, "P") > 1e-3, "{out}");
    let source = std::fs::read_to_string(path).unwrap().replace("ET (ZERO MO 'VARINTER')", "");
    let out = gibiane(&[&program("comp_sans_etat.dgibi", source.as_bytes())]);
    let all = text(&out.stdout) + &text(&out.stderr);
    assert!(!out.status.success() && all.contains("OPERANDE") && all.contains("EPSE"), "{all}");
}

#[test]
fn comp_reads_every_zone_of_its_fields_or_refuses() {
    let programs = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/programs");
    let path = programs.join("comp_multizone.dgibi");
    let out = succeeds(path.to_str().unwrap());
    let [free, held] = ["NM", "NW"].map(|n| scalar(&out, n));
    assert!(free < 1e-12 && (held - 5.0).abs() < 1e-12, "{free} {held}");

    // `W` is not of the model `M`: what a state gives on it must not be left aside,
    // neither temperatures nor an unknown component.
    let run = |name: &str, start: &str, end: &str| {
        let source = format!(
            "OPTI DIME 2 ELEM SEG2 ;
             M = MODE (DROI 1 (0. 0.) (1. 0.)) MECANIQUE ELASTIQUE BARR ;
             W = MODE (DROI 1 (0. 1.) (1. 1.)) MECANIQUE ELASTIQUE BARR ;
             A = (MANU CHML M 'EPSS' 0. 'EFFX' 0.) {start} ;
             B = (MATE M YOUN 1000. SECT 1. ALPH 1.E-4) ET (MANU CHML M 'EPSS' 0.01) {end} ;
             R = COMP M A B ;"
        );
        let out = gibiane(&[&program(&format!("comp_etranger_{name}.dgibi"), source.as_bytes())]);
        assert!(!out.status.success());
        text(&out.stdout) + &text(&out.stderr)
    };
    let (cold, hot) = ("ET (MANU CHML W 'T' 0.)", "ET (MANU CHML W 'T' 100.)");
    let unknown = "ET (MANU CHML W 'BIDO' 0.)";
    for (name, start, end, side) in
        [("temperatures", cold, hot, "CHE2"), ("finale", "", hot, "CHE3"), ("inconnue", unknown, "", "CHE2")]
    {
        let all = run(name, start, end);
        assert!(all.contains("hors du maillage") && all.contains(side), "{name}: {all}");
    }
}

#[test]
fn g_theta_refuses_bbar_in_both_plane_modes() {
    let programs = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/programs");
    let path = programs.join("gtheta_contraintes_planes.dgibi");
    assert!(scalar(&succeeds(path.to_str().unwrap()), "J").abs() < 1e-12);
    let source = std::fs::read_to_string(path).unwrap().replace("ELASTIQUE ;", "ELASTIQUE BBAR ;");
    for mode in ["CONT", "DEFO"] {
        let source = source.replace("PLAN CONT", &format!("PLAN {mode}"));
        let out = gibiane(&[&program(&format!("gtheta_bbar_{mode}.dgibi"), source.as_bytes())]);
        let all = text(&out.stdout) + &text(&out.stderr);
        assert!(!out.status.success() && all.contains("G_THETA avec BBAR"), "{mode}: {all}");
    }
}

//! VOLU between two surfaces, FACE, CHAN 'QUAF', CERC, TRAN, RACC and LIAI in whole
//! programs, against volumes, lengths and coordinates worked out here.

mod common;

use common::{Scalars, close, fails, listing};
use gibiane_core::ErrorKind;
use std::f64::consts::PI;

/// `MESU mesh`: length, area or volume, through the integral of 1 on the linear mesh, or
/// the unit exchange on it when it bounds a domain (a line does so in the plane only). `MEME a b`: do they share all nodes?
const MEASURE: &str = "DEBP MESU MA*MAILLAGE FO/MOT ; ML = CHAN LINE MA ;
     UN = MANU CHPO ML 'T' 1. NATURE DIFFUS ;
     SI (EXIS FO) ; MO = MODE ML THERMIQUE CONVECTION ; FL = CONV MO (MATE MO 'H' 1.) UN ;
       MX = MAXI (RESU FL) ;
     SINO ; MX = INTG (MODE ML THERMIQUE) UN ; FINSI ; FINP MX ;
     DEBP MEME MA*MAILLAGE MB*MAILLAGE ; NU = NBNO (MA ET MB) ;
     FINP ((EGA NU (NBNO MA)) ET (EGA NU (NBNO MB)) ET (EGA (NBEL MA) (NBEL MB))) ;";

fn ok(source: &str) -> gibiane_interp::Report {
    common::ok(&format!("{MEASURE} {source}"))
}

/// `S1` at `z = 0` and `S2` at `z = 2`, unit squares of 2 by 3 elements.
fn plates(surface: &str) -> String {
    format!(
        "OPTI DIME 3 ELEM {surface} ; A = 0. 0. 0. ; B = 1. 0. 0. ; UZ = 0. 0. 2. ;
         S1 = (DROI 2 A B) TRAN 3 (0. 1. 0.) ; S2 = S1 PLUS UZ ;"
    )
}

const KINDS: [(&str, &str, &str); 4] =
    [("QUA4", "CUB8", "CUB8"), ("TRI3", "PRI6", "PRI6"), ("QUA8", "CU20", "CU20"), ("TRI6", "PR15", "PR15")];

#[track_caller]
fn refused(source: &str, kind: ErrorKind, words: &str) {
    let e = fails(source, kind).to_string();
    assert!(e.contains(words), "{e}\n--- in ---\n{source}");
}

#[test]
fn volu_joins_two_surfaces_and_face_gives_them_back() {
    for (surface, elem, made) in KINDS {
        let r = ok(&format!(
            "{} OPTI ELEM {elem} ; V = S1 VOLU 4 S2 ; W = VOLU 4 S1 S2 ; X = S1 VOLU 4 TRAN UZ ;
             T = EXTR (ELEM V TYPE) 1 ; NV = NBEL V ; NW = NBEL W ; NX = NBEL X ; NS = NBEL S1 ;
             MV = MESU V ; MW = MESU W ; MX = MESU X ;
             F1 F2 F3 = FACE V ; G1 = FACE 1 V ; G2 = V FACE 2 ; G3 = FACE 3 V ; H2 = FACE 2 X ;
             I1 = MEME F1 S1 ; I2 = MEME F2 S2 ; I3 = MEME G1 S1 ; I4 = MEME G2 S2 ;
             A3 = MESU F3 BORD ; B3 = MESU G3 BORD ; C2 = MESU H2 BORD ; Z2 = MINI (COOR 3 H2) ; NE = NBEL (ENVE V) ;
             N3 = NBEL F3 ;",
            plates(surface)
        ));
        assert_eq!(r.word("T"), made);
        let count = 4 * r.int("NS");
        assert_eq!((r.int("NV"), r.int("NW"), r.int("NX")), (count, count, count));
        for name in ["MV", "MW", "MX"] {
            close(r.real(name), 2.0, 1e-12);
        }
        for name in ["I1", "I2", "I3", "I4"] {
            assert!(r.logical(name), "{surface} {name}");
        }
        // Around: the perimeter times the height.
        close(r.real("A3"), 8.0, 1e-12);
        close(r.real("B3"), 8.0, 1e-12);
        close(r.real("C2"), 1.0, 1e-12);
        close(r.real("Z2"), 2.0, 1e-12);
        assert_eq!(r.int("N3") + 2 * r.int("NS"), r.int("NE"));
    }
}

#[test]
fn volu_between_surfaces_grades_and_goes_on_from_a_volume() {
    let base = plates("QUA4");
    let r = ok(&format!(
        "{base} OPTI ELEM CUB8 ; V = S1 VOLU DINI 0.1 DFIN 0.4 S2 ; N = NBEL V ;
         L = V ELEM APPU LARG A ; ZL = MAXI (COOR 3 L) ;
         S3 = S2 PLUS (0. 0. 1.) ; W = V VOLU 1 S3 ; M = MESU W ; NW = NBEL W ;
         I1 = MEME (FACE 1 W) S1 ; I2 = MEME (FACE 2 W) S3 ;
         Y = W VOLU 1 TRAN (0. 0. 1.) ; MY = MESU Y ; ZY = MINI (COOR 3 (FACE 2 Y)) ;
         OPTI ELEM TET4 ; TT = S1 VOLU 1 S2 ; NT = NBEL TT ; MT = MESU TT ;"
    ));
    assert!(r.real("ZL") > 0.08 && r.real("ZL") < 0.16, "{}", r.real("ZL"));
    assert_eq!(r.int("N") % 6, 0);
    assert!(r.int("N") > 6 * 5 && r.int("N") < 6 * 20);
    close(r.real("M"), 3.0, 1e-12);
    assert_eq!(r.int("NW"), r.int("N") + 6);
    assert!(r.logical("I1") && r.logical("I2"));
    close(r.real("MY"), 4.0, 1e-12);
    close(r.real("ZY"), 4.0, 1e-12);
    assert_eq!(r.int("NT"), 36);
    close(r.real("MT"), 2.0, 1e-12);
}

/// The tetrahedra of a prism do not all turn like it: only real twists are refused.
#[test]
fn volu_fills_two_surfaces_with_tetrahedra() {
    for (surface, elem, per) in [("QUA4", "TET4", 6), ("TRI3", "TET4", 3), ("TRI6", "TE10", 3)] {
        let base = format!("{} OPTI ELEM {elem} ;", plates(surface));
        let r = ok(&format!(
            "{base} V = S1 VOLU 2 S2 ; NV = NBEL V ; NS = NBEL S1 ; M = MESU V ; T = EXTR (ELEM V TYPE) 1 ;
             W = S2 VOLU 2 S1 ; MW = MESU W ; A2 = MESU (FACE 2 V) BORD ; A3 = MESU (FACE 3 V) BORD ;"
        ));
        assert_eq!((r.int("NV"), r.word("T")), (2 * per * r.int("NS"), elem));
        for (name, size) in [("M", 2.0), ("MW", 2.0), ("A2", 1.0), ("A3", 8.0)] {
            close(r.real(name), size, 1e-12);
        }
        for top in ["S1 TOUR 40. (0.5 0. 0.) (0.5 1. 0.)", "S2 TOUR 180. (0.5 0.5 0.) (0.5 0.5 1.)"] {
            refused(&format!("{base} V = S1 VOLU 1 ({top}) ;"), ErrorKind::Mesh, "plats ou retournes");
        }
    }
}

#[test]
fn volu_refuses_surfaces_that_do_not_match_or_cross() {
    let base = format!("{} OPTI ELEM CUB8 ;", plates("QUA4"));
    for (top, kind, words) in [
        ("S2 = (DROI 3 A B) TRAN 3 (0. 1. 0.) PLUS UZ ;", ErrorKind::Mesh, "ne se correspondent pas"),
        ("S2 = CHAN TRI3 S2 ;", ErrorKind::Mesh, "ne se correspondent pas"),
        ("S2 = INVE S2 ;", ErrorKind::Mesh, "ne se correspondent pas"),
        ("S2 = S1 ;", ErrorKind::Mesh, "noeuds communs"),
        ("S2 = S2 TOUR 180. (0.5 0.5 0.) (0.5 0.5 1.) ;", ErrorKind::Mesh, "plats ou retournes"),
        ("S2 = S1 PLUS (0. 0. 0.) ;", ErrorKind::Mesh, ""),
        ("S2 = S1 TOUR 40. (0.5 0. 0.) (0.5 1. 0.) ;", ErrorKind::Mesh, "plats ou retournes"),
        ("OPTI ELEM CU20 ;", ErrorKind::Operand, "lineaire"),
        ("S2 = DROI 3 A B ;", ErrorKind::Mesh, "ne se correspondent pas"),
        ("OPTI ELEM CU20 ; S2 = CHAN QUAF S2 ; S1 = CHAN QUAF S1 ;", ErrorKind::Unsupported, "TRI3, QUA4"),
    ] {
        refused(&format!("{base} {top} V = S1 VOLU 2 S2 ;"), kind, words);
    }
    refused(&format!("{base} V = VOLU 0 S1 S2 ;"), ErrorKind::Mesh, "nul");
    refused(&format!("{base} V = VOLU 2 S1 ;"), ErrorKind::Unsupported, "d'une seule surface");
    refused(&format!("{base} V = VOLU 2 S1 S2 'GENE' ;"), ErrorKind::Unsupported, "GENE");
}

/// Far from zero, a curved side is still followed between its nodes: the overlaps here
/// are several times deeper than the last digit of the coordinates, 1/64.
#[test]
fn a_volume_far_from_zero_does_not_go_into_itself() {
    let far = 1e14;
    for [x, y, z] in [[0.0; 3], [far, 0.0, 0.0], [0.0, far, 0.0], [0.0, 0.0, far], [far; 3], [far, -far, far]]
    {
        let p = |a: f64, b: f64, c: f64| format!("({:?} {:?} {:?})", a + x, b + y, c + z);
        // The three last nodes of the top side, the extent of the second volume.
        let source = |top: [f64; 3], [low, long]: [f64; 2], by: f64| {
            let side = [(0.0, 0.0), (0.5, 0.0), (1.0, 0.0), (1.0, 0.5)];
            let nodes = side.into_iter().chain(top.map(|a| (a, 1.0))).chain([(0.0, 0.5)]);
            let nodes: Vec<String> = nodes.map(|(a, b)| p(a, b, 0.0)).collect();
            format!(
                "OPTI DIME 3 ELEM QUA8 ; S1 = MANU QUA8 {} ;
                 S2 = (DROI 1 {} {}) TRAN 1 (0. {long:?} 0.) ; V = (S1 ET S2) VOLU 1 TRAN (0. 0. 1.) ;
                 W = V VOLU 1 TRAN ({by:?} 0. 0.5) ; N = NBEL W ;",
                nodes.join(" "),
                p(2.0, low, -1.0),
                p(3.0, low, -1.0),
            )
        };
        let bulging = |by| source([0.0, -0.5, -1.0], [0.0, 1.0], by);
        let hollow = |by| source([2.0, 1.5, 1.0], [0.2, 0.1], by);
        for refusal in [bulging(-0.95), bulging(-1.0625), bulging(-1.1875), bulging(-1.375), hollow(-1.25)] {
            refused(&refusal, ErrorKind::Mesh, "recouvre");
        }
        for source in [bulging(-0.8125), hollow(-1.05), hollow(-1.0625)] {
            assert_eq!(ok(&source).int("N"), 4, "{source}");
        }
    }
}

/// A curved side that reaches 1.125 between nodes at 1, one that stands back to 0.88
/// between nodes at 1 and more, and rings of 270 degrees that go on.
#[test]
fn a_volume_goes_on_beside_itself_but_not_into_itself() {
    let curved = |middle: &str, other: &str, by: &str| {
        format!(
            "OPTI DIME 3 ELEM QUA8 ;
             S1 = MANU QUA8 (0. 0. 0.) (0.5 0. 0.) (1. 0. 0.) (1. 0.5 0.) {middle} (0. 0.5 0.) ;
             S2 = {other} ; V = (S1 ET S2) VOLU 1 TRAN (0. 0. 1.) ;
             W = V VOLU 1 TRAN ({by} 0. 0.5) ; N = NBEL W ;"
        )
    };
    let bulging = |by| {
        let other = "(DROI 1 (2. 0. -1.) (3. 0. -1.)) TRAN 1 (0. 1. 0.)";
        curved("(0. 1. 0.) (-0.5 1. 0.) (-1. 1. 0.)", other, by)
    };
    let hollow = |by| {
        let other = "(DROI 1 (2. 0.2 -1.) (3. 0.2 -1.)) TRAN 1 (0. 0.1 0.)";
        curved("(2. 1. 0.) (1.5 1. 0.) (1. 1. 0.)", other, by)
    };
    let ring = |z: &str, angle: &str| {
        format!(
            "OPTI DIME 3 ELEM QUA4 ; A = 0. 0. {z} ; B = 1. 0. {z} ; S = (DROI 2 A B) TRAN 2 (0. 1. 0.) ;
             O = 3. 0. {z} ; P = 3. 1. {z} ; V = S VOLU 6 ROTA 270. O P ;
             W = V VOLU 6 ROTA {angle} O P ; N = NBEL W ;"
        )
    };
    for by in ["-0.95", "-0.89"] {
        refused(&bulging(by), ErrorKind::Mesh, "recouvre");
    }
    refused(&hollow("-1.15"), ErrorKind::Mesh, "recouvre");
    for source in [bulging("-0.86"), hollow("-1.05"), hollow("-1.11")] {
        assert_eq!(ok(&source).int("N"), 4);
    }
    for z in ["0.", "1.E8", "1.E14"] {
        refused(&ring(z, "180."), ErrorKind::Mesh, "recouvre");
        assert_eq!(ok(&ring(z, "90.")).int("N"), 48);
    }
}

#[test]
fn face_is_strict_about_its_operands() {
    let v = format!("{} OPTI ELEM CUB8 ; V = S1 VOLU 2 S2 ;", plates("QUA4"));
    for (call, kind, words) in [
        ("X = FACE 0 V ;", ErrorKind::Mesh, "FACE 0"),
        ("X = FACE 4 V ;", ErrorKind::Mesh, "FACE 4"),
        ("X = FACE (-1) V ;", ErrorKind::Mesh, "FACE -1"),
        ("X = FACE 1. V ;", ErrorKind::Operand, "en trop"),
        ("X = FACE 1 S1 ;", ErrorKind::Mesh, "doit etre un volume"),
        ("X = FACE 1 (V ET (V PLUS (5. 0. 0.))) ;", ErrorKind::Mesh, "ne sort pas directement de VOLU"),
        ("X = COTE 1 V ;", ErrorKind::Operand, "employer FACE"),
    ] {
        refused(&format!("{v} {call}"), kind, words);
    }
    // Moved, turned over or merged, a volume keeps its faces.
    let r = ok(&format!(
        "{v} W = V PLUS (0. 0. 5.) ; Z1 = MINI (COOR 3 (FACE 1 W)) ; Z2 = MAXI (COOR 3 (FACE 2 W)) ;
         OPTI ELEM QUA4 ; R = S1 VOLU ROTA 4 90. (3. 0. 0.) (3. 1. 0.) ; Q2 = FACE 2 R ;
         X1 = MINI (COOR 1 Q2) ; X2 = MAXI (COOR 1 Q2) ; AQ = MESU Q2 BORD ;"
    ));
    assert_eq!((r.real("Z1"), r.real("Z2")), (5.0, 7.0));
    close(r.real("X1"), 3.0, 1e-12);
    close(r.real("X2"), 3.0, 1e-12);
    close(r.real("AQ"), 1.0, 1e-12);
}

/// Nodes of a block of 2 by 3 by 4 cubes: one per vertex, edge, face and cell.
#[test]
fn chan_quaf_counts_vertices_edges_faces_and_cells() {
    let base = format!("{} OPTI ELEM CUB8 ; V = S1 VOLU 4 S2 ;", plates("QUA4"));
    let r = ok(&format!(
        "{base} Q = CHAN 'QUAF' V ; T = EXTR (ELEM Q TYPE) 1 ; NB = NBEL Q ; NN = NBNO Q ;
         D = CHAN 'QUAD' Q ; TD = EXTR (ELEM D TYPE) 1 ; ND = NBNO D ;
         L = CHAN 'LINE' Q ; TL = EXTR (ELEM L TYPE) 1 ; NL = NBNO L ;
         E = ENVE Q ; TE = EXTR (ELEM E TYPE) 1 ; NE = NBEL E ; AE = MESU E BORD ; MQ = MESU Q ;
         C = CONT (CHAN QUAF S1) ; TC = EXTR (ELEM C TYPE) 1 ; NC = NBEL C ;
         K = Q ELEM 1 ; PC = BARY K ; NK = NBNO K ; PK = K POIN PROC PC ; DK = NORM (PK MOIN PC) ;
         R = CHAN QUAF (S1 ET V) ; NR = NBNO R ; P = NBEL (CHAN POI1 Q) ;"
    ));
    let (vertices, edges, faces, cells) =
        (3 * 4 * 5, 2 * 4 * 5 + 3 * 3 * 5 + 3 * 4 * 4, 3 * 3 * 4 + 2 * 4 * 4 + 2 * 3 * 5, 24);
    assert_eq!((r.word("T"), r.word("TD"), r.word("TL")), ("CU27", "CU20", "CUB8"));
    assert_eq!((r.int("NB"), r.int("NN")), (cells, vertices + edges + faces + cells));
    assert_eq!((r.int("ND"), r.int("NL")), (vertices + edges, vertices));
    assert_eq!((r.word("TE"), r.int("NE"), r.word("TC")), ("QUA9", 2 * (6 + 8 + 12), "SEG3"));
    close(r.real("AE"), 10.0, 1e-12);
    close(r.real("MQ"), 2.0, 1e-12);
    assert_eq!(r.int("NC"), 10);
    assert_eq!(r.int("NK"), 27);
    assert!(r.real("DK") < 1e-12);
    // The surface shares the face centres of the volume.
    assert_eq!((r.int("NR"), r.int("P")), (r.int("NN"), r.int("NN")));
}

#[test]
fn chan_quaf_of_every_other_kind() {
    for (points, linear, complete, nodes, size) in [
        ("A B", "SEG2", "SEG3", 3, 0.0),
        ("A B C", "TRI3", "TRI7", 7, 3.0),
        ("A B D C", "QUA4", "QUA9", 9, 6.0),
        ("A B C E", "TET4", "TE15", 15, 4.0),
        ("A B D C E", "PYR5", "PY19", 19, 8.0),
        ("A B C E F G", "PRI6", "PR21", 21, 12.0),
    ] {
        let measure = match linear {
            "SEG2" => "S = 0. ;",
            "TRI3" | "QUA4" => "S = MESU Q BORD ;",
            _ => "S = MESU Q ;",
        };
        let r = ok(&format!(
            "OPTI DIME 3 ; A = 0. 0. 0. ; B = 2. 0. 0. ; C = 0. 3. 0. ; D = 2. 3. 0. ;
             E = 0. 0. 4. ; F = 2. 0. 4. ; G = 0. 3. 4. ;
             M = MANU {linear} {points} ; Q = CHAN 'QUAF' M ; T = EXTR (ELEM Q TYPE) 1 ; N = NBNO Q ;
             {measure} L = CHAN LINE Q ; I = EGA (NBNO (L ET M)) (NBNO M) ;
             Z = CHAN QUAF (CHAN QUAD M) ; TZ = EXTR (ELEM Z TYPE) 1 ; NZ = NBNO Z ;"
        ));
        assert_eq!((r.word("T"), r.int("N")), (complete, nodes));
        assert_eq!((r.word("TZ"), r.int("NZ")), (complete, nodes));
        close(r.real("S"), size, 1e-12);
        assert!(r.logical("I"), "{complete}");
    }
}

/// All the new element kinds, in a mesh saved and read back.
#[test]
fn new_elements_survive_an_archive_and_reach_the_exports() {
    let dir = std::env::temp_dir().join(format!("gibiane-meshing-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let base = dir.to_str().unwrap().to_owned();
    let prologue = format!(
        "{} OPTI ELEM CUB8 ; V = S1 VOLU 1 S2 ; Q = CHAN QUAF V ;
         OPTI ELEM TRI6 ; T1 = (DROI 1 A B) TRAN 1 (0. 1. 0.) ; P = T1 VOLU 1 TRAN UZ ; PQ = CHAN QUAF P ;
         OPTI ELEM TE10 ; TQ = CHAN QUAF (T1 VOLU 1 TRAN UZ) ;
         Y = MANU PYR5 (0. 0. 0.) (1. 0. 0.) (1. 1. 0.) (0. 1. 0.) (0. 0. 1.) ;
         YD = CHAN QUAD Y ; YQ = CHAN QUAF Y ;
         LI3 = LIAI 2.1 T1 (T1 PLUS UZ) ; LI4 = LIAI 2.1 S1 S2 ;
         LS = CHAN LINE T1 ; LI1 = LIAI 2.1 LS (LS PLUS UZ) ;
         LQ = CHAN QUAD S1 ; LI8 = LIAI 2.1 LQ (LQ PLUS UZ) ;
         D1 = MANU SEG2 A B ; R2 = RACC 2.1 D1 (D1 PLUS UZ) ;
         D3 = CHAN QUAD D1 ; R3 = RACC 2.1 D3 (D3 PLUS UZ) ;
         X = Q ET P ET PQ ET TQ ET YD ET YQ ET (CHAN QUAF S1) ET (CHAN QUAF T1)
             ET LI1 ET LI3 ET LI4 ET LI8 ET R2 ET R3 ;",
        plates("QUA4")
    );
    let r = ok(&format!(
        "{prologue} L = ELEM X TYPE ; NT = DIME L ; NN = NBNO X ; NB = NBEL X ; MV = MESU V ;
         ZF = MAXI (COOR 3 (FACE 2 V)) ; OPTI SAUV '{base}/x.sauv' ; SAUV X V ; OUBL X ; OUBL V ;
         OPTI REST '{base}/x.sauv' ; REST ; L = ELEM X TYPE ;
         N2 = DIME L ; NN2 = NBNO X ; NB2 = NBEL X ; MV2 = MESU V ; ZF2 = MAXI (COOR 3 (FACE 2 V)) ;
         OPTI SORT '{base}/x' ; SORT VTK X ;
         OPTI SORT '{base}/y' ; SORT AVS X ;"
    ));
    assert_eq!(r.int("NT"), 14);
    assert_eq!((r.int("NT"), r.int("NN"), r.int("NB")), (r.int("N2"), r.int("NN2"), r.int("NB2")));
    assert_eq!((r.real("MV"), r.real("ZF")), (r.real("MV2"), r.real("ZF2")));
    std::fs::remove_dir_all(dir).unwrap();
}

/// The points of a VTK cell 29: on the unit cube each one has a place of its own.
#[test]
fn a_cu27_is_written_in_the_order_of_vtk() {
    let file = std::env::temp_dir().join(format!("gibiane-cu27-{}", std::process::id()));
    ok(&format!(
        "OPTI DIME 3 ELEM QUA4 ; S = (DROI 1 (0. 0. 0.) (2. 0. 0.)) TRAN 1 (0. 2. 0.) ;
         OPTI ELEM CUB8 ; Q = CHAN QUAF (S VOLU 1 TRAN (0. 0. 2.)) ;
         OPTI SORT '{}' ; SORT VTK Q ;",
        file.to_str().unwrap()
    ));
    let path = [file.clone(), file.with_extension("vtk")].into_iter().find(|p| p.exists()).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    std::fs::remove_file(path).unwrap();
    let mut words = text.split_whitespace().skip_while(|w| *w != "POINTS").skip(3);
    let points: Vec<[i64; 3]> = (0..27)
        .map(|_| [0, 1, 2].map(|_| words.next().unwrap().parse::<f64>().unwrap().round() as i64))
        .collect();
    let mut words = words.skip_while(|w| *w != "CELLS").skip(4);
    let cell: Vec<[i64; 3]> =
        (0..27).map(|_| points[words.next().unwrap().parse::<usize>().unwrap()]).collect();
    assert!(text.lines().any(|l| l.trim() == "29"));
    let middle = |a: [i64; 3], b: [i64; 3]| [0, 1, 2].map(|k| (a[k] + b[k]) / 2);
    // vtkTriQuadraticHexahedron: corners, lower, upper and rising edges, x, y and z
    // faces, centre.
    let (c, mut wanted) = (&cell[..8], cell[..8].to_vec());
    for (a, b) in [
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
        (0, 7),
        (1, 6),
        (0, 5),
        (3, 6),
        (0, 2),
        (4, 6),
        (0, 6),
    ] {
        wanted.push(middle(c[a], c[b]));
    }
    assert_eq!(cell, wanted);
}

#[test]
fn no_finite_element_on_complete_elements_nor_joints() {
    let base = format!("{} OPTI ELEM CUB8 ; V = S1 VOLU 1 S2 ;", plates("QUA4"));
    for (mesh, words) in [
        ("CHAN QUAF V", "CU27 (CHAN 'QUAD' ou 'LINE'"),
        ("CHAN QUAF S1", "QUA9 (CHAN"),
        ("CHAN QUAF (CHAN TRI3 S1)", "TRI7 (CHAN"),
        ("CHAN QUAD (MANU PYR5 A B (1. 1. 0.) (0. 1. 0.) UZ)", "PY13 (CHAN 'LINE'"),
        ("CHAN QUAF (MANU TET4 A B (0. 1. 0.) UZ)", "TE15 (CHAN"),
        ("LIAI 2.5 S1 S2", "LIA4"),
        ("RACC 2.5 (MANU SEG2 A B) (MANU SEG2 UZ (1. 0. 2.))", "RAC2"),
    ] {
        for physics in ["MECANIQUE ELASTIQUE", "THERMIQUE", "THERMIQUE CONVECTION"] {
            let e = fails(&format!("{base} M = {mesh} ; MO = MODE M {physics} ;"), ErrorKind::Unsupported);
            assert!(e.to_string().contains(&format!("pas d'element fini sur {words}")), "{e}");
        }
    }
    // Back to a quadratic element, a finite element exists again.
    let r = ok(&format!(
        "{base} M = CHAN QUAD (CHAN QUAF V) ; MO = MODE M THERMIQUE ;
         X = INTG MO (MANU CHPO M 'SCAL' 1. NATURE DIFFUS) ;"
    ));
    close(r.real("X"), 2.0, 1e-12);
}

#[test]
fn cerc_draws_every_documented_arc() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; O = 0. 0. ; A = 1. 0. ; B = 0. 1. ; C = (-1.) 0. ; D = 2. 0. ;
         P = (2. ** 0.5) / 2. ; M = P P ; N = P (-1. * P) ;
         L1 = CERC 60 A O B ; L2 = CERC 60 'CENTR' A O B ; L3 = CERC 60 'PASS' A M B ;
         L4 = CERC 180 PASS A N B ; L5 = CERC 60 'ROTA' 90. A O ; L6 = CERC 60 ROTA (-90.) A O ;
         L7 = CERC 120 ROTA 360. A O 'ELIM' ; L8 = CERC 120 ROTA 360. A O ;
         X1 = MESU L1 BORD ; X2 = MESU L2 BORD ; X3 = MESU L3 BORD ; X4 = MESU L4 BORD ; X5 = MESU L5 BORD ; X7 = MESU L7 BORD ;
         Y6 = MINI (COOR 2 L6) ; N7 = NBNO L7 ; N8 = NBNO L8 ; Q5 = COOR 2 (POIN L5 FINA) ;
         E = (DROI 1 D A) CERC 60 O B ; XE = MESU E BORD ; NE = NBEL E ;
         F = B CERC 60 O (DROI 1 A D) ; XF = MESU F BORD ;
         G = (CERC 60 A O B) CERC 60 O C ; XG = MESU G BORD ;
         H = (DROI 1 B A) CERC 60 O ; XH = MESU H BORD ; NH = NBNO H ; NG = NBEL H ;
         K = (DROI 1 D A) CERC 60 ROTA 90. O ; XK = MESU K BORD ;");
    let quarter = 120.0 * (PI / 240.0).sin();
    for name in ["X1", "X2", "X3", "X5"] {
        close(r.real(name), quarter, 1e-12);
    }
    close(r.real("X4"), 3.0 * quarter, 1e-12);
    close(r.real("X7"), 240.0 * (PI / 120.0).sin(), 1e-12);
    close(r.real("Y6"), -1.0, 1e-12);
    close(r.real("Q5"), 1.0, 1e-12);
    assert_eq!((r.int("N7"), r.int("N8")), (120, 121));
    close(r.real("XE"), 1.0 + quarter, 1e-12);
    close(r.real("XF"), 1.0 + quarter, 1e-12);
    close(r.real("XG"), 2.0 * quarter, 1e-12);
    assert_eq!((r.int("NE"), r.int("NH"), r.int("NG")), (61, 61, 61));
    close(r.real("XH"), 2f64.sqrt() + quarter, 1e-12);
    close(r.real("XK"), 1.0 + quarter, 1e-12);
    // Around a slanted axis in space the radius is the distance to the axis.
    let r = ok("OPTI DIME 3 ELEM SEG3 ; A = 1. 0. 7. ; L = CERC 40 ROTA 180. A (0. 0. 0.) (0. 0. 3.) ;
         P = POIN L FINA ; X1 X2 X3 = COOR P ; T = EXTR (ELEM L TYPE) 1 ;
         H1 = COOR 2 (POIN (CHAN POI1 L) 2) ;");
    close(r.real("H1"), (PI / 80.0).sin(), 1e-12);
    close(r.real("X1"), -1.0, 1e-12);
    close(r.real("X3"), 7.0, 1e-12);
    assert_eq!(r.word("T"), "SEG3");
}

#[test]
fn cerc_accepts_rounded_radii_and_refuses_false_arcs() {
    let base = "OPTI DIME 2 ELEM SEG2 ; O = 0. 0. ; A = 1. 0. ;";
    let base = &format!("{MEASURE} {base}");
    let (report, lines) = listing(&format!("{base} B = 0. 1.0009 ; L = CERC 10 A O B ; X = MESU L BORD ;"));
    assert!(report.error.is_none());
    close(report.real("X"), 20.0 * (PI / 40.0).sin() * 1.00045, 1e-6);
    let warned = |lines: &[String]| lines.iter().any(|l| l.contains("CERC : les extremites"));
    assert!(warned(&lines) || report.warnings.iter().any(|w| w.contains("CERC : les extremites")));
    let (report, lines) = listing(&format!("{base} B = 0. 1.0000001 ; L = CERC 10 A O B ;"));
    assert!(report.error.is_none() && !warned(&lines) && report.warnings.is_empty());
    for (call, words) in [
        ("L = CERC 10 A O (0. 1.002) ;", "egale distance"),
        ("L = CERC 10 A O (0. 2.) ;", "egale distance"),
        ("L = CERC 10 A O (-1. 0.) ;", "alignes"),
        ("L = CERC 10 PASS A O (-1. 0.) ;", "alignes"),
        ("L = CERC 10 PASS A A (0. 1.) ;", "alignes"),
        ("L = CERC 10 ROTA 0. A O ;", "angle nul"),
        ("L = CERC 10 ROTA 361. A O ;", "360"),
        ("L = CERC 10 ROTA 90. A O ELIM ;", "ELIM demande"),
        ("L = CERC 2 ROTA 360. A O ELIM ;", "au moins 3"),
        ("L = CERC 10 ROTA 90. A A ;", "sur l'axe"),
        ("L = CERC 0 A O (0. 1.) ;", "nul"),
    ] {
        refused(&format!("{base} {call}"), ErrorKind::Mesh, words);
    }
}

#[test]
fn tran_sweeps_lines_in_several_pieces_and_refuses_flat_ones() {
    let base = "OPTI DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 1. 0. ; C = 3. 0. ; D = 4. 0. ; UY = 0. 1. ;";
    let r = ok(&format!(
        "{base} S = ((DROI 2 A B) ET (DROI 3 C D)) TRAN 2 UY ; X = MESU S ; N = NBEL S ;
         L = (DROI 2 A B) ET (DROI 2 C B) ; T = L TRAN 1 UY ; XT = MESU T ;
         XJ = MESU (CONT T) BORD ;"
    ));
    close(r.real("X"), 2.0, 1e-12);
    assert_eq!(r.int("N"), 10);
    close(r.real("XT"), 3.0, 1e-12);
    // One surface: the shared node is not doubled.
    close(r.real("XJ"), 8.0, 1e-12);
    for call in [
        "S = (DROI 2 A B) TRAN 1 (1. 0.) ;",
        "S = ((DROI 2 A B) ET (DROI 2 (5. 0.) (5. 1.))) TRAN 1 UY ;",
        "S = ((DROI 1 A B) ET (DROI 1 B (0. 0.5))) TRAN 1 UY ;",
    ] {
        refused(&format!("{base} {call}"), ErrorKind::Mesh, "plats ou retournes");
    }
    refused(
        &format!("{base} S = ((DROI 1 A B) ET (DROI 1 B C) ET (DROI 1 B (1. 2.))) TRAN 1 (0.3 1.) ;"),
        ErrorKind::Mesh,
        "ramifiee",
    );
    refused(&format!("{base} S = (DROI 1 A B) TRAN 1 (0. 0.) ;"), ErrorKind::Mesh, "");
}

/// Two paths join two points of a contour: the one that follows it from the first.
#[test]
fn elem_comp_follows_a_closed_line() {
    let r = ok("OPTI DIME 2 ELEM QUA4 ; A = 0. 0. ; B = 4. 0. ; S = (DROI 4 A B) TRAN 2 (0. 2.) ;
         C = POIN S PROC (4. 2.) ; D = POIN S PROC (0. 2.) ; K = CONT S ;
         L1 = K ELEM COMP A B ; L2 = K ELEM COMP D A ; L3 = K ELEM COMP A D ; L4 = K ELEM COMP C B ;
         N1 = NBEL L1 ; N2 = NBEL L2 ; N3 = NBEL L3 ; N4 = NBEL L4 ;
         I3 = EGA (POIN L3 INIT) A ; F3 = EGA (POIN L3 FINA) D ;
         O = DROI 4 A B ; P = O POIN 2 ; Q = O POIN 4 ; U = O ELEM COMP Q P ; NU = NBEL U ;
         IU = EGA (POIN U INIT) Q ;");
    assert_eq!((r.int("N1"), r.int("N2"), r.int("N3"), r.int("N4")), (4, 2, 10, 10));
    assert!(r.logical("I3") && r.logical("F3"));
    // An open line is still described from the first point, whichever way it runs.
    assert_eq!((r.int("NU"), r.logical("IU")), (2, true));
}

#[test]
fn racc_and_liai_join_what_faces() {
    let r = ok("OPTI DIME 2 ELEM SEG2 DENS 0.5 ; A = 0. 0. ; B = 2. 0. ;
         L1 = DROI 4 A B ; L2 = INVE (L1 PLUS (0. 0.01)) ;
         R = RACC L1 L2 ; T = EXTR (ELEM R TYPE) 1 ; N = NBEL R ; M = NBNO R ;
         OPTI ELEM RAC2 ; S = L1 RACC 0.02 L2 ; NS = NBEL S ;
         V = DROI 2 (0. 0.01) (1. 0.01) ; OPTI ELEM SEG3 ;
         W1 = DROI 2 A B ; W2 = W1 PLUS (0. 0.01) ; W = RACC 0.02 W1 W2 ; TW = EXTR (ELEM W TYPE) 1 ;
         X = RACC 0.02 L1 V ; NX = NBEL X ;");
    assert_eq!((r.word("T"), r.int("N"), r.int("M"), r.int("NS")), ("RAC2", 4, 10, 4));
    assert_eq!((r.word("TW"), r.int("NX")), ("RAC3", 2));
    let r = ok(&format!(
        "{} OPTI ELEM LIA4 ; R = LIAI 2.001 S1 S2 ; T = EXTR (ELEM R TYPE) 1 ; N = NBEL R ; M = NBNO R ;
         Q = S2 PLUS (0. 0. (-2.)) ; X = LIAISON 1.E-6 S1 (INVE Q) ; NX = NBEL X ;",
        plates("QUA4")
    ));
    assert_eq!((r.word("T"), r.int("N"), r.int("M"), r.int("NX")), ("LIA4", 6, 24, 6));

    let base = "OPTI DIME 2 ELEM SEG2 DENS 0.5 ; A = 0. 0. ; B = 2. 0. ; L1 = DROI 4 A B ;";
    for (call, kind, words) in [
        ("R = RACC 0.02 L1 (L1 PLUS (0. 0.03)) ;", ErrorKind::Mesh, "aucun element"),
        // The default distance is the tenth of the density.
        ("R = RACC L1 (L1 PLUS (0. 0.06)) ;", ErrorKind::Mesh, "aucun element"),
        ("R = RACC 0.02 L1 L1 ;", ErrorKind::Mesh, "noeuds communs"),
        ("R = RACC 0.02 L1 (CHAN QUAD (L1 PLUS (0. 0.01))) ;", ErrorKind::Mesh, "memes types"),
        ("R = RACC 0.02 L1 (DROI 3 (0. 0.01) (2. 0.01)) ;", ErrorKind::Mesh, "aucun element"),
        ("R = RACC 0.02 L1 (L1 PLUS (0. 0.01)) (L1 PLUS (0. 0.02)) ;", ErrorKind::Unsupported, "trois"),
        ("R = LIAI 0.02 L1 (L1 PLUS (0. 0.01)) ;", ErrorKind::Operand, "employer RACC"),
        ("OPTI ELEM RAC2 ; R = L1 TRAN 1 (0. 1.) ;", ErrorKind::Operand, "surface"),
        ("OPTI ELEM TRI7 ;", ErrorKind::Unsupported, "QUAF"),
    ] {
        refused(&format!("{base} {call}"), kind, words);
    }
    refused(&format!("{} R = RACC 2.1 S1 S2 ;", plates("QUA4")), ErrorKind::Operand, "employer LIAI");
    let joint = "R = RACC 0.02 L1 (L1 PLUS (0. 0.01)) ;";
    refused(&format!("{base} {joint} S = R TRAN 1 (0. 1.) ;"), ErrorKind::Operand, "surface");
}

/// Whole programs of an outside review, each of which gave a false mesh.
#[test]
fn false_meshes_of_the_review_are_refused_or_right() {
    let square = "OPTI DIME 3 ELEM QUA4 ; A = 0. 0. 0. ; B = 1. 0. 0. ; S = (DROI 1 A B) TRAN 1 (0. 1. 0.) ;
         T = S PLUS (0. 0. 1.) ; V = S VOLU 1 T ;";
    let line = "OPTI DIME 3 ELEM QUA4 ; A = 0. 0. 0. ; B = 1. 0. 0. ; C = 0.2 0. 0. ; D = 0.2 0. 1. ;";
    let circle = "OPTI DIME 2 ELEM SEG2 ; A = 1. 0. ; O = 0. 0. ;";
    for (program, words) in [
        (format!("{square} W = V VOLU 1 S ;"), "recouvre"),
        (format!("{square} OPTI ELEM TET4 ; W = V VOLU 1 (T PLUS (0. 0. 1.)) ;"), "memes faces"),
        (
            format!("{line} S = ((DROI 1 A B) ET (DROI 1 C B) ET (DROI 1 C D)) TRAN 1 (0. 1. 0.) ;"),
            "plats ou retournes",
        ),
        (format!("{circle} L = CERC 1 ROTA 360. A O ;"), "au moins 3 SEG2"),
        (format!("{circle} L = CERC 2 ROTA 360. A O ;"), "au moins 3 SEG2"),
        (format!("{circle} L = MANU SEG2 A A ; R = RACC 0.1 L (L PLUS (0. 0.01)) ;"), "confondus"),
        (format!("{line} L = MANU TRI3 A B B ; R = LIAI 0.1 L (L PLUS (0. 0. 0.01)) ;"), "confondus"),
    ] {
        refused(&program, ErrorKind::Mesh, words);
    }
    let r = ok("OPTI DIME 3 ELEM PR15 ; A = 0. 0. 0. ; B = 1. 0. 0. ; S = (DROI 1 A B) TRAN 1 (0. 1. 0.) ;
         V = S VOLU 1 (S PLUS (0. 0. 1.)) ; KS = EXTR (ELEM S TYPE) 1 ; K = EXTR (ELEM V TYPE) 1 ; M = MESU V ;
         W = V VOLU 1 TRAN (0. 0. 1.) ; N = NBEL W ; N3 = NBEL (FACE 3 W) ; MW = MESU W ;");
    assert_eq!((r.word("KS"), r.word("K")), ("TRI6", "PR15"));
    assert_eq!((r.int("N"), r.int("N3")), (4, 8));
    close(r.real("M"), 1.0, 1e-12);
    close(r.real("MW"), 2.0, 1e-12);
}

/// One archive with the complete and joining elements, a harmonic model, options and
/// given matrices that are not symmetric: written again after it is read, it is the same.
#[test]
fn new_elements_share_an_archive_with_harmonics_options_and_given_matrices() {
    let base = std::env::temp_dir().join(format!("gibiane-meshing-all-{}", std::process::id()));
    let (first, second) = (format!("{}-1.sauv", base.display()), format!("{}-2.sauv", base.display()));
    let names = "Q PR R2 K3 KA KQ MO CF";
    ok(&format!(
        "{} OPTI ELEM CUB8 ; Q = CHAN QUAF (S1 VOLU 1 S2) ;
         PR = CHAN QUAD (MANU PRI6 A B (0. 1. 0.) UZ (1. 0. 2.) (0. 1. 2.)) ;
         L = MANU SEG2 A B ; R2 = RACC 2.1 L (L PLUS UZ) ;
         K3 = MANU RIGI R2 (MOTS UX) 'QUEL' (PROG 1. 2. 3. 4. 5. 6. 7. 8. 9. 10. 11. 12. 13. 14. 15. 16.) ;
         OPTI DIME 2 ELEM SEG2 MODE FOUR 2 RESO ITER PREC 1.E-9 NORM AUTO ERRE IGNO ; CF = OPTI CONF ;
         C = 1. 0. ; D = 2. 0. ; E = 2. 1. ; F = 1. 1. ; OPTI ELEM QUA4 ;
         MO = MODE ((DROI 1 C D) TRAN 1 (0. 1.)) MECANIQUE ELASTIQUE ;
         KA = MANU RIGI (MANU SEG2 C D) (MOTS UX) 'ANTI' (PROG 0. 3. 0.) ;
         KQ = MANU RIGI (MANU SEG2 E F) (MOTS UX) 'QUEL' (PROG 1. 2. 3. 4.) ;
         OPTI SAUV '{first}' ; SAUV {names} ;",
        plates("QUA4")
    ));
    let r = ok(&format!(
        "OPTI REST '{first}' ; REST ; OPTI SAUV '{second}' ; SAUV {names} ; OPTI CONF CF ;
         M = VALE MODE ; S = VALE RESO ; P = VALE PREC ;
         TQ = EXTR (ELEM Q TYPE) 1 ; TP = EXTR (ELEM PR TYPE) 1 ; TR = EXTR (ELEM R2 TYPE) 1 ;"
    ));
    let read = |path: &str| std::fs::read_to_string(path).unwrap();
    let (before, after) = (read(&first), read(&second));
    std::fs::remove_file(&first).unwrap();
    std::fs::remove_file(&second).unwrap();
    assert_eq!(before, after);
    assert_eq!((r.word("M"), r.word("S"), r.real("P")), ("FOUR", "ITERATIVE", 1e-9));
    assert_eq!((r.word("TQ"), r.word("TP"), r.word("TR")), ("CU27", "PR15", "RAC2"));
}

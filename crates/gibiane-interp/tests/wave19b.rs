//! `HOMO`, `CER3`, `SYMT`, `POSI`, `INTG` of an `EVOLUTIO` and `RIGIDITE * CHPOINT`.

mod common;

use common::{Scalars, close, fails, ok};
use gibiane_core::ErrorKind::{Mesh, Operand, Unsupported, Value};

#[test]
fn homothety_moves_points_and_meshes_about_the_centre() {
    let r = ok("OPTI DIME 2 ELEM QUA4 ; C = 1. 1. ; A = 2. 1. ; B = 2. 3. ;
         P = A HOMO 3. C ; X = COOR 1 P ; Y = COOR 2 P ;
         Q = HOMO B -0.5 C ; QX = COOR 1 Q ; QY = COOR 2 Q ;
         L = DROI 2 A B ; S = COUL (L TRAN 3 (1. 0.)) ROUG ; M = S HOMO 2. C ;
         NS = NBNO S ; NM = NBNO M ; ES = NBEL S ; EM = NBEL M ;
         AS = MESU S ; AM = MESU M ; T = TYPE (ELEM M 'QUA4') ;
         N = S HOMO -1. C ; AN = MESU N ;");
    close(r.real("X"), 4.0, 1e-15);
    close(r.real("Y"), 1.0, 1e-15);
    close(r.real("QX"), 0.5, 1e-15);
    close(r.real("QY"), 0.0, 1e-15);
    assert_eq!((r.int("NS"), r.int("ES")), (r.int("NM"), r.int("EM")));
    close(r.real("AM"), 4.0 * r.real("AS"), 1e-14);
    // A rotation by 180 degrees in the plane keeps the orientation.
    close(r.real("AN"), r.real("AS"), 1e-14);
}

#[test]
fn objects_moved_together_keep_sharing_their_nodes() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; O = 0. 0. ; A = 1. 0. ; B = 2. 0. ;
         L1 = DROI 1 A B ; L2 = DROI 1 B (2. 1.) ;
         M1 M2 = L1 L2 HOMO 2. O ; N = NBNO (M1 ET M2) ;
         P1 P2 = HOMO 2. A B O ; X = (COOR 1 P1) + (COOR 1 P2) ;");
    assert_eq!(r.int("N"), 3);
    close(r.real("X"), 6.0, 1e-15);
}

/// A point reflection reverses the space in 3D: volumes are turned back, so the
/// reflected block still carries a positive stiffness.
#[test]
fn a_negative_ratio_in_space_keeps_volumes_the_right_way_out() {
    let r = ok("OPTI DIME 3 ELEM CUB8 ; O = 0. 0. 0. ; A = 1. 0. 0. ;
         S = (DROI 1 O A) TRAN 1 (0. 1. 0.) ; V = VOLU S TRAN 1 (0. 0. 1.) ;
         W = V HOMO -2. (3. 0. 0.) ; VV = MESU V ; VW = MESU W ;
         MO = MODE W MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 100. NU 0. ;
         B = W POIN 'PLAN' (7. 0. 0.) (7. 1. 0.) (7. 0. 1.) 1.E-6 ; E = W POIN 'PLAN' (9. 0. 0.) (9. 1. 0.) (9. 0. 1.) 1.E-6 ;
         U = RESO ((RIGI MO MA) ET (BLOQ UX UY UZ E)) (FORC FX -1. B) ; UX = EXTR U 'UX' (B POIN 1) ;");
    close(r.real("VW"), 8.0 * r.real("VV"), 1e-14);
    assert!(r.real("UX") < 0.0, "{}", r.real("UX"));
}

#[test]
fn homothety_refuses_bad_ratios_and_operands() {
    let start = "OPTI DIME 2 ELEM SEG2 ; O = 0. 0. ; A = 1. 0. ; L = DROI 1 O A ;";
    fails(&format!("{start} M = L HOMO 0. O ;"), Value);
    fails(&format!("{start} M = L HOMO 1.E308 (-9. -9.) ;"), Mesh);
    fails(&format!("{start} M = L HOMO 2. ;"), Operand);
    fails(&format!("{start} M = L HOMO O ;"), Operand);
    fails(&format!("{start} M = HOMO 2. O ;"), Operand);
    fails(&format!("{start} M N = L A HOMO 2. O ;"), Operand);
    fails(&format!("{start} M = L HOMO 2. 3. O ;"), Operand);
}

#[test]
fn an_arc_goes_through_its_three_points() {
    // Three quarters of the circle of radius 2 about (1, 1), 45 degrees an element.
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 3. 1. ; B = -1. 1. ; C = 1. -1. ;
         L = CER3 6 A B C ; N = NBEL L ; S = MESU L ; H = 24. * (SIN 22.5) ;
         P = L POIN 'INITIAL' ; Q = L POIN 'FINAL' ; X = COOR 1 P ; Y = COOR 2 Q ;
         M = CER3 A B C 'DINI' 1. 'DFIN' 1. ; NM = NBEL M ;");
    assert_eq!(r.int("N"), 6);
    close(r.real("S"), r.real("H"), 1e-14);
    assert_eq!((r.real("X"), r.real("Y")), (3.0, -1.0));
    // A length of 1.5 pi R cut by 1.
    assert_eq!(r.int("NM"), 9);
    // A line for P1 is extended by the arc; without P3, the arc closes it.
    let r = ok("OPTI DIME 2 ELEM SEG2 ; O = 3. -2. ; A = 3. 1. ; D = DROI 1 O A ;
         L = CER3 4 D (1. 3.) (-1. 1.) ; N = NBEL L ; K = CER3 4 D (1. 3.) ; NK = NBNO K ;");
    assert_eq!((r.int("N"), r.int("NK")), (5, 5));
}

#[test]
fn arcs_in_space_and_their_grading() {
    // The quarter circle of radius 1 of a tilted plane.
    let r = ok("OPTI DIME 3 ELEM SEG3 ; O = 0. 0. 0. ; A = 1. 0. 0. ; C = 0. 0.6 0.8 ;
         B = 0.6 0.48 0.64 ; L = CER3 4 A B C ; N = NBEL L ; NN = NBNO L ;
         X = COOR 1 L ; Y = COOR 2 L ; Z = COOR 3 L ;
         E = MAXI (((X * X) + (Y * Y) + (Z * Z)) - 1.) ABS ;
         P = MAXI ((Y * 0.8) - (Z * 0.6)) ABS ;");
    assert_eq!((r.int("N"), r.int("NN")), (4, 9));
    assert!(r.real("E") <= 1e-15, "{:e}", r.real("E"));
    assert!(r.real("P") <= 1e-15, "{:e}", r.real("P"));
}

/// Negative counts and omitted ones follow the densities, as `DROI` does.
#[test]
fn an_arc_is_graded_by_its_densities() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 10. 0. ; B = 0. 10. ; C = -10. 0. ;
         L = CER3 -5 A B C 'DINI' 2. 'DFIN' 8. ; N = NBEL L ;
         F = MESU (L ELEM 1) ; G = MESU (L ELEM 5) ;
         OPTI DENS 4. ; K = CER3 A B C ; NK = NBEL K ;");
    assert_eq!(r.int("N"), 5);
    assert!(r.real("G") > 3.0 * r.real("F"), "{} {}", r.real("F"), r.real("G"));
    // Half a circle of radius 10 cut in lengths of 4.
    assert_eq!(r.int("NK"), 8);
}

#[test]
fn arcs_that_cannot_be_drawn_are_refused() {
    let start = "OPTI DIME 2 ELEM SEG2 ; A = 1. 0. ; B = 0. 1. ; C = -1. 0. ;";
    fails(&format!("{start} L = CER3 4 A (2. 0.) (3. 0.) ;"), Mesh);
    fails(&format!("{start} L = CER3 4 A A B ;"), Mesh);
    fails(&format!("{start} L = CER3 4 A B A ;"), Mesh);
    fails(&format!("{start} L = CER3 0 A B C ;"), Mesh);
    fails(&format!("{start} L = CER3 -4 A B C ;"), Mesh);
    fails(&format!("{start} L = CER3 -4 A B C 'DINI' -1. 'DFIN' 1. ;"), Value);
    fails(&format!("{start} L = CER3 1 A B C ;"), Mesh);
    fails(&format!("{start} L = CER3 4 A B ;"), Operand);
    fails(&format!("{start} L = CER3 4. A B C ;"), Operand);
}

/// A half model held by `SYMT` gives the displacements of the whole symmetric
/// one. The line of symmetry is inclined at 30 degrees.
#[test]
fn a_half_plate_with_symt_matches_the_whole_one() {
    let r = ok("OPTI DIME 2 ELEM QUA4 MODE PLAN CONT ;
         D = (COS 30.) (SIN 30.) ; N = (0. - (SIN 30.)) (COS 30.) ;
         O = 0. 0. ; E = D * 2. ;
         S = (DROI 4 O E) TRAN 2 N ; R = S SYME 'DROIT' O E ; T = S ET R ; ELIM 1.E-9 T ;
         TOP = E PLUS N ; LOW = TOP SYME 'DROIT' O E ;
         Q = S POIN 'PROC' TOP ; QR = T POIN 'PROC' LOW ; Q2 = T POIN 'PROC' TOP ;
         M1 = MODE S MECANIQUE ELASTIQUE ; MA1 = MATE M1 YOUN 1000. NU 0.3 ;
         MT = MODE T MECANIQUE ELASTIQUE ; MAT = MATE MT YOUN 1000. NU 0.3 ;
         G = S POIN 'DROIT' O (O PLUS N) 1.E-6 ; GT = T POIN 'DROIT' O (O PLUS N) 1.E-6 ;
         F = 0.7 -1.3 ; FR = (F SYME 'DROIT' O E) ;
         K1 = (RIGI M1 MA1) ET (BLOQ UX UY G) ET (SYMT 'DEPL' O E S 1.E-6) ;
         KT = (RIGI MT MAT) ET (BLOQ UX UY GT) ;
         U1 = RESO K1 (FORC F Q) ; UT = RESO KT ((FORC F Q2) ET (FORC FR QR)) ;
         UX = EXTR U1 'UX' Q ; UY = EXTR U1 'UY' Q ; VX = EXTR UT 'UX' Q2 ; VY = EXTR UT 'UY' Q2 ;
         BIG = MAXI (REDU UT S) ABS ; DIF = MAXI ((REDU U1 S) - (REDU UT S)) ABS 'AVEC' (MOTS 'UX' 'UY') ;");
    close(r.real("UX"), r.real("VX"), 1e-12);
    close(r.real("UY"), r.real("VY"), 1e-12);
    assert!(r.real("DIF") <= 1e-12 * r.real("BIG"), "{:e}", r.real("DIF"));
}

/// The same in space, about an inclined plane.
#[test]
fn a_half_block_with_symt_matches_the_whole_one() {
    let r = ok("OPTI DIME 3 ELEM CUB8 ;
         D1 = (COS 30.) (SIN 30.) 0. ;
         D2 = (0. - ((SIN 30.) * (COS 20.))) ((COS 30.) * (COS 20.)) (SIN 20.) ;
         N = ((SIN 30.) * (SIN 20.)) (0. - ((COS 30.) * (SIN 20.))) (COS 20.) ;
         O = 0. 0. 0. ; E = D1 * 2. ;
         S = (DROI 2 O E) TRAN 2 D2 ; V = VOLU S TRAN 2 N ; R = V SYME 'PLAN' O D1 D2 ;
         T = V ET R ; ELIM 1.E-9 T ;
         TOP = (E PLUS D2) PLUS N ; LOW = TOP SYME 'PLAN' O D1 D2 ;
         Q = V POIN 'PROC' TOP ; QT = T POIN 'PROC' TOP ; QR = T POIN 'PROC' LOW ;
         M1 = MODE V MECANIQUE ELASTIQUE ; MA1 = MATE M1 YOUN 1000. NU 0.3 ;
         MT = MODE T MECANIQUE ELASTIQUE ; MAT = MATE MT YOUN 1000. NU 0.3 ;
         G = V POIN 'PLAN' O D2 N 1.E-6 ; GT = T POIN 'PLAN' O D2 N 1.E-6 ;
         F = 0.7 -1.3 0.4 ; FR = F SYME 'PLAN' O D1 D2 ;
         K1 = (RIGI M1 MA1) ET (BLOQ DEPL G) ET (SYMT 'DEPL' O D1 D2 V 1.E-6) ;
         KT = (RIGI MT MAT) ET (BLOQ DEPL GT) ;
         U1 = RESO K1 (FORC F Q) ; UT = RESO KT ((FORC F QT) ET (FORC FR QR)) ;
         BIG = MAXI (REDU UT V) ABS ;
         DIF = MAXI ((REDU U1 V) - (REDU UT V)) ABS 'AVEC' (MOTS 'UX' 'UY' 'UZ') ;");
    assert!(r.real("DIF") <= 1e-12 * r.real("BIG"), "{:e} {:e}", r.real("DIF"), r.real("BIG"));
}

/// A beam clamped at both ends and loaded at mid-span, halved by `SYMT`: the
/// deflection is `P (2 L)^3 / (192 E I)`. The beam is inclined in the plane.
#[test]
fn rotations_are_held_on_an_inclined_beam_in_the_plane() {
    let r = ok("OPTI DIME 2 ELEM SEG2 MODE PLAN CONT ;
         D = 0.8 0.6 ; N = -0.6 0.8 ; O = 0. 0. ; A = D * -2. ;
         L = DROI 2 A O ; MO = MODE L MECANIQUE ELASTIQUE POUT ;
         MA = MATE MO YOUN 1000. NU 0.3 SECT 1. INRZ 0.1 ;
         K = (RIGI MO MA) ET (BLOQ UX UY RZ A) ET (SYMT 'DEPL' 'ROTA' O (O PLUS N) L 1.E-6) ;
         U = RESO K (FORC (N * 1.5) O) ;
         W = ((EXTR U 'UX' O) * -0.6) + ((EXTR U 'UY' O) * 0.8) ;
         V = ((EXTR U 'UX' O) * 0.8) + ((EXTR U 'UY' O) * 0.6) ; T = EXTR U 'RZ' O ;");
    close(r.real("W"), 3.0 * 4.0_f64.powi(3) / (192.0 * 100.0), 1e-12);
    assert!(r.real("V").abs() <= 1e-15 && r.real("T").abs() <= 1e-15);
}

/// In space the two rotations in the plane of symmetry are held, not the one
/// about its normal.
#[test]
fn rotations_are_held_on_an_inclined_beam_in_space() {
    // Axis (1 2 2)/3, load along (2 1 -2)/3.
    let start = "OPTI DIME 3 ELEM SEG2 ;
         D = (1. / 3.) (2. / 3.) (2. / 3.) ; T1 = (2. / 3.) (1. / 3.) (-2. / 3.) ;
         T2 = (2. / 3.) (-2. / 3.) (1. / 3.) ; O = 0. 0. 0. ; A = D * -2. ;
         L = DROI 2 A O ; MO = MODE L MECANIQUE ELASTIQUE POUT ;
         MA = MATE MO YOUN 1000. NU 0.25 SECT 1. INRY 0.1 INRZ 0.1 TORS 0.2 VECT T1 ;
         S = SYMT 'DEPL' 'ROTA' O T1 T2 L 1.E-6 ;
         K = (RIGI MO MA) ET (BLOQ DEPL ROTA A) ET S ;";
    let r = ok(&format!(
        "{start} U = RESO K (FORC (T1 * 1.5) O) ; TW = RESO K (MOME (D * 5.) O) ;
         W = ((EXTR U 'UX' O) * 2. + (EXTR U 'UY' O) - ((EXTR U 'UZ' O) * 2.)) / 3. ;
         R = ((EXTR TW 'RX' O) + ((EXTR TW 'RY' O) * 2.) + ((EXTR TW 'RZ' O) * 2.)) / 3. ;"
    ));
    close(r.real("W"), 3.0 * 4.0_f64.powi(3) / (192.0 * 100.0), 1e-11);
    // Torsion of the half: M L / (G J).
    close(r.real("R"), 5.0 * 2.0 / (400.0 * 0.2), 1e-11);
}

#[test]
fn symmetry_about_a_plane_normal_to_the_axis_of_revolution() {
    let r = ok("OPTI DIME 2 ELEM QUA4 MODE AXIS ; A = 1. 0. ; B = 2. 0. ;
         S = (DROI 2 A B) TRAN 2 (0. 1.) ; TOP = S POIN 'DROIT' (0. 1.) (1. 1.) 1.E-6 ;
         MO = MODE S MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 1000. NU 0.3 ; H = BLOQ UZ TOP ;
         K = (RIGI MO MA) ET H ET (SYMT 'DEPL' 'ROTA' (0. 0.) (1. 0.) S 1.E-6) ;
         U = RESO K (DEPI H 0.01) ; UR = EXTR U 'UR' B ;");
    close(r.real("UR"), -0.3 * 0.01 * 2.0, 1e-12);
}

/// Without `FLOT1`, a tenth of the current density.
#[test]
fn symt_takes_its_tolerance_from_the_density() {
    let start = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; P = 0.5 0.05 ;";
    ok(&format!("{start} OPTI DENS 1. ; K = SYMT 'DEPL' A B P ;"));
    let e = fails(&format!("{start} OPTI DENS 0.1 ; K = SYMT 'DEPL' A B P ;"), Value);
    assert!(e.message.contains("aucun noeud"), "{e}");
    fails(&format!("{start} K = SYMT 'DEPL' A B P ;"), Operand);
    for (call, kind) in [
        ("A B P 1.", Operand),
        ("'DEPL' A A P 1.", Mesh),
        ("'DEPL' A P 1.", Operand),
        ("'DEPL' A B P -1.", Value),
        ("'DEPL' A B P 1. 2.", Operand),
        ("'DEPL' A B (VIDE 'MAILLAGE') 1.", Value),
    ] {
        fails(&format!("{start} K = SYMT {call} ;"), kind);
    }
    fails(
        "OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; B = 1. 0. 0. ; C = 2. 0. 0. ; K = SYMT 'DEPL' A B C A 1. ;",
        Mesh,
    );
    fails("OPTI DIME 1 ; K = SYMT 'DEPL' 1. ;", Operand);
}

#[test]
fn positions_in_lists() {
    let r = ok("OPTI DIME 2 ; L = LECT 5 7 5 9 ; A = POSI 5 'DANS' L ; B = POSI 4 'DANS' L ;
         C = POSI 5 'DANS' L 'TOUS' ; NC = DIME C ; C2 = EXTR C 2 ;
         Z = POSI 1 'DANS' L 'TOUS' ; NZ = DIME Z ;
         D = POSI (LECT 9 5 1) 'DANS' L ; D1 = EXTR D 1 ; D2 = EXTR D 2 ; D3 = EXTR D 3 ;
         R = PROG 0.3 1. 2. ; E = POSI (0.1 * 3.) 'DANS' R ; F = POSI 1.001 'DANS' R ;
         G = POSI 1.001 'DANS' R 0.01 ; H = POSI (PROG 2. 4.) 'DANS' R ; H1 = EXTR H 1 ; H2 = EXTR H 2 ;
         W = MOTS 'UX' 'UY' 'uy' ; I = POSI 'UY' 'DANS' W ; J = POSI 'uy' 'DANS' W 'NOCA' 'TOUS' ;
         NJ = DIME J ; K = POSI (MOTS 'UY' 'AB') 'DANS' W ; K1 = EXTR K 1 ; K2 = EXTR K 2 ;
         M = POSI 'an' 'DANS' 'banane' 'TOUS' ; M1 = EXTR M 1 ; M2 = EXTR M 2 ;
         P = 0. 0. ; Q = 1. 0. ; T = P ET Q ; N = POSI Q 'DANS' T ;
         V = POSI (Q ET P) 'DANS' T ; V1 = EXTR V 1 ; DD = POSI 'DANS' 'DANS' (MOTS 'AB' 'DANS') ;");
    for (name, value) in [
        ("A", 1),
        ("B", 0),
        ("NC", 2),
        ("C2", 3),
        ("NZ", 0),
        ("D1", 4),
        ("D2", 1),
        ("D3", 0),
        ("E", 1),
        ("F", 0),
        ("G", 2),
        ("H1", 3),
        ("H2", 0),
        ("I", 2),
        ("NJ", 2),
        ("K1", 2),
        ("K2", 0),
        ("M1", 2),
        ("M2", 4),
        ("N", 2),
        ("V1", 2),
        ("DD", 2),
    ] {
        assert_eq!(r.int(name), value, "{name}");
    }
}

#[test]
fn positions_that_are_not_defined_are_refused() {
    let start = "L = LECT 1 2 ; R = PROG 1. 2. ; W = MOTS 'A' ;";
    for (call, kind) in [
        ("1. 'DANS' L", Operand),
        ("1 'DANS' R", Operand),
        ("'A' 'DANS' L", Operand),
        ("L 'DANS' L 'TOUS'", Operand),
        ("1 'DANS' 2", Operand),
        ("1 L", Operand),
        ("1 'DANS'", Operand),
        ("1 'DANS' L 0.1", Operand),
        ("1 'DANS' L 'NOCA'", Operand),
        ("1. 'DANS' R -1.", Value),
        ("1 'DANS' L 'RIEN'", Unsupported),
        ("1 'DANS' L 3", Operand),
    ] {
        fails(&format!("{start} X = POSI {call} ;"), kind);
    }
}

#[test]
fn integrals_of_curves() {
    let r = ok("E = EVOL 'MANU' (PROG 0. 1. 2.) (PROG 1. -1. 1.) ;
         A = INTG E ; B = INTG E 'ABS' ; C = INTG E 'BORN' 0.5 1.5 ; D = INTG E 'ABS' 'BORN' 1.5 0.5 ;
         F = INTG E 'INDI' 1 2 ; G = INTG E 'ABS' 'INDI' 3 1 ; H = INTG E 'BORN' -1. 0. ;
         I = INTG E 'BORN' 1. 1. ;
         J = INTG E 'BORN' (PROG 0. 2.) (PROG 1. 1.) ; J1 = EXTR J 1 ; J2 = EXTR J 2 ;
         K = INTG E 'INDI' (LECT 1 1) (LECT 3 2) 'ABS' ; K1 = EXTR K 1 ; K2 = EXTR K 2 ;
         E2 = E ET (EVOL 'MANU' (PROG 0. 2.) (PROG 3. 3.)) ;
         M = INTG E2 ; M2 = EXTR M 2 ;
         N = INTG E2 'BORN' (PROG 0. 1.) (PROG 1. 2.) ; N2 = EXTR (EXTR N 'IE2') 2 ; T = TYPE N ;
         BIG = EVOL 'MANU' (PROG 0. 1.) (PROG 1.E308 -1.E308) ; Z = INTG BIG 'ABS' ;
         DOWN = EVOL 'MANU' (PROG 2. 0.) (PROG 0. 2.) ; DB = INTG DOWN 'BORN' 0. 1. ;");
    for (name, value) in [
        ("A", 0.0),
        ("B", 1.0),
        ("C", -0.5),
        ("D", -0.5),
        ("F", 0.0),
        ("G", -1.0),
        ("H", 1.0),
        ("I", 0.0),
        ("J1", 0.0),
        ("J2", -0.0),
        ("K1", 1.0),
        ("K2", 0.5),
        ("M2", 6.0),
        ("N2", 3.0),
        ("Z", 5e307),
        ("DB", 1.5),
    ] {
        assert_eq!(r.real(name), value, "{name}");
    }
    assert_eq!(r.word("T"), "NUAGE");
}

#[test]
fn integrals_that_are_not_defined_are_refused() {
    let start = "E = EVOL 'MANU' (PROG 0. 1.) (PROG 1. 1.) ;";
    for (call, kind) in [
        ("E 'BORN' 1.", Operand),
        ("E 'BORN' 0. 1. 'INDI' 1 2", Operand),
        ("E 'INDI' 0 1", Value),
        ("E 'INDI' 1 3", Value),
        ("E 'INDI' 1. 2.", Operand),
        ("E 'BORN' (PROG 0.) (PROG 1. 1.)", Value),
        ("E 2.", Operand),
        ("(EVOL 'MANU' (PROG 0. 1. 0.) (PROG 1. 1. 1.)) 'BORN' 0. 1.", Value),
        ("(EVOL 'MANU' (PROG -1.E308 1.E308) (PROG 1. 1.))", Value),
    ] {
        fails(&format!("{start} X = INTG {call} ;"), kind);
    }
}

/// A cantilever plate: `K U` with its conditions gives the loads, without them
/// the loads and reactions.
#[test]
fn a_matrix_times_a_field_balances_loads_and_reactions() {
    let r = ok("OPTI DIME 2 ELEM QUA4 MODE PLAN CONT ; A = 0. 0. ; B = 3. 0. ;
         S = (DROI 3 A B) TRAN 2 (0. 1.) ; G = S POIN 'DROIT' A (0. 1.) 1.E-6 ;
         H = S POIN 'DROIT' B (3. 1.) 1.E-6 ;
         MO = MODE S MECANIQUE ELASTIQUE ; MA = MATE MO YOUN 1000. NU 0.3 ; K = RIGI MO MA ;
         CL = BLOQ UX UY G ; CH = BLOQ UX H ;
         RL = RELA 1. UY (S POIN 'PROC' B) - 1. UY (S POIN 'PROC' (3. 1.)) ;
         KT = K ET CL ET CH ET RL ; F = (FORC FY -2. B) ET (DEPI CH 0.01) ; U = RESO KT F ;
         R = REAC (CL ET CH ET RL) U ; N = MAXI (F ET R) ABS ;
         E1 = MAXI ((KT * U) - F) ABS ;
         E2 = MAXI ((K * U) - (F ET R)) ABS 'AVEC' (MOTS 'FX' 'FY') ;
         E3 = MAXI (((CL ET CH ET RL) * U) + R) ABS 'AVEC' (MOTS 'FX' 'FY') ;
         E4 = MAXI ((U * KT) - (KT * U)) ABS ;
         E5 = MAXI (((3. * K) * U) - ((K * U) * 3.)) ABS ;
         E6 = MAXI (((K ET (2. * K)) * U) - ((K * U) * 3.)) ABS ;
         V = MAXI (KT * U) ABS 'AVEC' (MOTS 'FLX') ;");
    for name in ["E1", "E2", "E3", "E4", "E5", "E6"] {
        assert!(r.real(name) <= 1e-12 * r.real("N"), "{name} = {:e}", r.real(name));
    }
    close(r.real("V"), 0.01, 1e-12);
}

#[test]
fn products_name_their_components_after_the_duals() {
    let r = ok("OPTI DIME 2 ELEM QUA4 ; S = (DROI 1 (0. 0.) (1. 0.)) TRAN 1 (0. 1.) ;
         MT = MODE S THERMIQUE ; KT = COND MT (MATE MT K 2.) ; T = MANU CHPO S 1 'T' 1. ;
         Q = KT * T ; NQ = EXTR (EXTR Q 'COMP') 1 ; Z = MAXI Q ABS ;
         MD = MODE S DIFFUSION FICK INCO 'CB' 'JCB' ; KD = COND MD (MATE MD KD 2.) ;
         C = MANU CHPO S 1 'CB' 1. ; NC = EXTR (EXTR (KD * C) 'COMP') 1 ;");
    assert_eq!((r.word("NQ"), r.word("NC")), ("Q", "JCB"));
    assert!(r.real("Z") <= 1e-15);
}

/// A matrix that is not symmetric is applied by rows, and terms that cancel keep
/// their digits.
#[test]
fn products_keep_rows_and_digits() {
    let r = ok("OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = MANU SEG2 A B ;
         K = MANU RIGI L (MOTS UX) 'QUEL' (PROG 1. 2. 3. 4.) ;
         U = (MANU CHPO A 1 'UX' 5.) ET (MANU CHPO B 1 'UX' 7.) ;
         F = K * U ; FA = EXTR F 'FX' A ; FB = EXTR F 'FX' B ;
         S = MANU RIGI L (MOTS UX) 'QUEL' (PROG 3. -3. -3. 3.) ;
         V = (MANU CHPO A 1 'UX' (1. + 2.220446049250313E-16)) ET (MANU CHPO B 1 'UX' 1.) ;
         D = EXTR (S * V) 'FX' A ;");
    assert_eq!((r.real("FA"), r.real("FB")), (19.0, 43.0));
    assert_eq!(r.real("D"), 3.0 * f64::EPSILON);
    fails(
        "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; K = RIGI UX 1.E300 A ; F = K * (MANU CHPO A 1 'UX' 1.E10) ;",
        Value,
    );
    fails("OPTI DIME 2 ; A = 0. 0. ; K = RIGI UX 1. A ; F = K + (MANU CHPO A 1 'UX' 1.) ;", Operand);
}

/// Each segment used to be rounded before the sum.
#[test]
fn integrals_keep_what_large_segments_leave() {
    let r = ok("E = EVOL 'MANU' (PROG 0. 1. 2.) (PROG 1.E16 1. -1.E16) ; A = INTG E ;
         B = INTG E 'BORN' 0. 2. ; C = INTG E 'BORN' 2. 0. ; D = INTG E 'INDI' 1 3 ;
         T = EVOL 'MANU' (PROG 0. 3.) (PROG -1. 1.) ; F = INTG T 'BORN' 1. 2. ;
         G = INTG T 'ABS' 'BORN' 1. 2. ;
         U = EVOL 'MANU' (PROG 0. 6. 9.) (PROG -2. 3. -1.) ; H = (INTG U 'BORN' 1. 7.) ;
         V = EVOL 'MANU' (PROG -1.E308 1.E308) (PROG 0. 1.E-300) ; I = INTG V 'BORN' 0. 1. ;");
    for (name, value) in [
        ("A", 1.0),
        ("B", 1.0),
        ("C", -1.0),
        ("D", 1.0),
        ("F", 0.0),
        ("G", 1.0 / 6.0),
        // 5 (-7/6 + 3) / 2 + (3 + 5/3) / 2, whose thirds add up.
        ("H", 83.0 / 12.0),
        ("I", 5e-301),
    ] {
        assert_eq!(r.real(name), value, "{name}");
    }
}

#[test]
fn absolute_integrals_neither_overflow_nor_vanish() {
    let of = |x: &str, y: &str| format!("X = INTG (EVOL 'MANU' (PROG {x}) (PROG {y})) 'ABS' ;");
    for (x, y, value) in [
        ("0. 4.", "-1.E308 4.E307", 1.6571428571428572e308),
        ("0. 5.E-324", "-1.E308 1.E308", 2.4703282292062327e-16),
        ("0. 1.", "1.E308 5.E-324", 5e307),
        ("0. 1.", "-1.E308 5.E-324", 5e307),
        ("0. 1.", "-1.E308 -1.E308", 1e308),
        ("0. 1.E308", "5.E-324 -5.E-324", 2.4703282292062327e-16),
        // Many crossings over one denominator.
        ("PAS 1. 40.", "20 * (PROG 1. -2.) 1.", 40.0 * 5.0 / 6.0),
    ] {
        let source = of(x, y).replace("20 * (PROG 1. -2.)", &"1. -2. ".repeat(20)).replace("PAS", "0. PAS");
        assert_eq!(ok(&source).real("X"), value, "{x} {y}");
    }
    fails(&of("0. 5.", "-1.E308 1.E308"), Value);
    fails(&of("0. 2.", "1.E308 1.E308"), Value);
}

/// What cancels between segments leaves nothing behind, over one denominator or many.
#[test]
fn absolute_integrals_cancel_exactly() {
    let integral = |x: &[f64], y: &[f64]| {
        let list = |v: &[f64]| v.iter().map(|a| format!("{a:.17E}")).collect::<Vec<_>>().join(" ");
        let source = format!("X = INTG (EVOL 'MANU' (PROG {}) (PROG {})) 'ABS' ;", list(x), list(y));
        ok(&source).real("X")
    };
    // Eighteen crossings forth and one back, as long as all of them.
    let x: Vec<f64> = (0..19).map(f64::from).chain([0.0]).collect();
    assert_eq!(integral(&x, &[1e100, -2e100].repeat(10)), 0.0);
    // A crossing from s to -(d - 1) s is s (d - 2 + 2 / d) over one step, and
    // 1 / k - 1 / (k + 1) - 1 / (k (k + 1)) is zero. A level segment takes what is whole.
    let s = 2.0_f64.powi(332);
    for count in [7, 100] {
        let (mut x, mut y, mut whole) = (vec![0.0], vec![s], 0.0);
        for k in (1..=count).map(|k| f64::from(3 * k)) {
            for (d, sign) in [(k, 1.0), (k + 1.0, -1.0), (k * (k + 1.0), -1.0)] {
                let at: f64 = x[x.len() - 1];
                x.extend([at, at + sign]);
                y.extend([s, -s * (d - 1.0)]);
                whole += sign * (d - 2.0);
            }
        }
        let at = x[x.len() - 1];
        x.extend([at, at - whole / 2.0]);
        y.extend([s, s]);
        assert_eq!(integral(&x, &y), 0.0, "{count}");
        let at = x[x.len() - 1];
        x.extend([at, at + 1.0]);
        y.extend([1.0, 1.0]);
        assert_eq!(integral(&x, &y), 1.0, "{count}");
    }
}

/// The line rises by 1 over 1e12: small beside the rest, but not for the tolerance.
#[test]
fn symt_tells_the_side_of_a_slightly_inclined_line() {
    let plane = "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; P = 1.E12 1. ;";
    let space = "OPTI DIME 3 ELEM SEG2 ; A = 0. 0. 0. ; P = 1.E12 1. 0. ; C = 0. 0. 1. ;";
    for (start, call) in [
        (plane, "A P P"),
        (plane, "A P A"),
        (plane, "P A P"),
        (plane, "A P (5.E11 0.5)"),
        (plane, "A P (0. 0.0099)"),
        (space, "A P C P"),
        (space, "C P A A"),
        (space, "P A C C"),
        (space, "A P C (5.E11 0.5 7.)"),
        // Another plane, whose points are nearly aligned.
        (space, "A P (1.E12 0. 0.) (3. 4. 0.)"),
    ] {
        ok(&format!("{start} K = SYMT 'DEPL' {call} 0.01 ;"));
    }
    for (start, call) in [
        (plane, "A P (1.E12 0.)"),
        (plane, "P A (1.E12 0.)"),
        (plane, "A P (0. 0.0101)"),
        (space, "A P C (1.E12 0. 0.)"),
        (space, "C A P (1.E12 0. 5.)"),
        (space, "A P (1.E12 0. 0.) (3. 4. 0.02)"),
    ] {
        let e = fails(&format!("{start} K = SYMT 'DEPL' {call} 0.01 ;"), Value);
        assert!(e.message.contains("aucun noeud"), "{call}: {e}");
    }
    // Sizes whose squares are out of range.
    for size in ["1.E-200", "1.E200", "1.7E308"] {
        ok(&format!("OPTI DIME 2 ELEM SEG2 ; P = {size} {size} ; K = SYMT 'DEPL' (0. 0.) P P 0. ;"));
    }
}

/// The condition is `n . u = 0` with the small component of `n` as well.
#[test]
fn symt_keeps_the_small_components_of_the_normal() {
    let r = ok("OPTI DIME 2 ELEM SEG2 MODE PLAN CONT ; A = 0. 0. ; P = 1.E14 1. ;
         F = (SYMT 'DEPL' A P A 0.01) * (MANU CHPO A 2 'UX' 1.E14 'UY' 1.) ; X = MAXI F ABS ;
         G = (SYMT 'DEPL' A P A 0.01) * (MANU CHPO A 1 'UX' 1.E14) ; Y = MAXI G ABS ;");
    assert!(r.real("X") <= 1e-15, "{}", r.real("X"));
    close(r.real("Y"), 1.0, 1e-15);
}

#[test]
fn homothety_rounds_once() {
    let along = |p: &str, ratio: &str, o: &str| {
        ok(&format!("OPTI DIME 2 ELEM SEG2 ; X = COOR 1 (({p} 0.) HOMO {ratio} ({o} 0.)) ;")).real("X")
    };
    for (p, ratio, o, value) in [
        ("0.00001", "1.", "1.E12", 1e-5),
        ("0.00001", "-1.", "1.E12", 2e12),
        // 1 + 2^-50 and 1e12: 1e-5 (1 + 2^-50) - 1e12 2^-50.
        ("0.00001", "(1. + (2. ** -50))", "1.E12", 1e-5 - 1e12 / (1_u64 << 50) as f64),
        ("1.E308", "2.", "1.E308", 1e308),
        ("-1.E308", "0.5", "1.E308", 0.0),
        ("5.E-324", "1.", "1.E308", 5e-324),
    ] {
        assert_eq!(along(p, ratio, o), value, "{p} {ratio} {o}");
    }
    fails("OPTI DIME 2 ELEM SEG2 ; P = (1.E308 0.) HOMO -1. (-1.E308 0.) ;", Mesh);
}

/// The rise of an arc that is nearly straight, by both operators, in the plane and in
/// space, at its nodes and in the middle of its SEG3.
#[test]
fn nearly_straight_arcs_keep_their_rise() {
    for operator in ["CER3 {n}", "CERC {n} 'PASS'"] {
        for (n, elem) in [(4, "SEG2"), (1, "SEG3"), (2, "SEG3")] {
            for rise in ["3.E-9", "-3.E-9", "1.E-14", "1.E-300"] {
                let draw = operator.replace("{n}", &n.to_string());
                let value: f64 = rise.replace(".E", "e").parse().unwrap();
                let r = ok(&format!(
                    "OPTI DIME 2 ELEM {elem} ; L = {draw} (0. 0.) (1. {rise}) (2. 0.) ;
                     Y = COOR 2 L ; X = MAXI Y ABS ; S = (MAXI Y) + (MINI Y) ;
                     OPTI DIME 3 ; M = {draw} (0. 0. 1.) (0. {rise} 2.) (0. 0. 3.) ; Z = MAXI (COOR 2 M) ABS ;"
                ));
                close(r.real("X"), value.abs(), 1e-15);
                close(r.real("S"), value, 1e-15);
                close(r.real("Z"), value.abs(), 1e-15);
            }
        }
    }
}

/// A rise whose angle is below every double, seen from the ends of the chord.
#[test]
fn arcs_keep_a_rise_far_below_their_chord() {
    let third = 1e-300 * 4.0 / 3.0;
    for operator in ["CER3 4", "CERC 4 'PASS'"] {
        for elem in ["SEG2", "SEG3"] {
            for (middle, end, rise, top) in [
                ("1.E30", "2.E30", "1.E-300", 1e-300),
                ("1.E30", "2.E30", "-1.E-300", -1e-300),
                ("5.E99", "1.E100", "1.E-300", 1e-300),
                ("1.E30", "2.E30", "5.E-324", 5e-324),
                // Off the middle, the top is above the point given.
                ("0.5E30", "2.E30", "1.E-300", third),
            ] {
                let r = ok(&format!(
                    "OPTI DIME 2 ELEM {elem} ; L = {operator} (0. 0.) ({middle} {rise}) ({end} 0.) ;
                     X = (MAXI (COOR 2 L)) + (MINI (COOR 2 L)) ; OPTI DIME 3 ;
                     M = {operator} (0. 0. 0.) ({middle} 0. {rise}) ({end} 0. 0.) ;
                     Z = (MAXI (COOR 3 M)) + (MINI (COOR 3 M)) ;"
                ));
                assert_eq!((r.real("X"), r.real("Z")), (top, top), "{operator} {elem} {middle} {rise}");
            }
        }
        // Graded by its end densities.
        let r = ok(&format!(
            "OPTI DIME 2 ELEM SEG2 ; L = {operator} (0. 0.) (1.E30 1.E-300) (2.E30 0.)
             'DINI' 4.E29 'DFIN' 6.E29 ; Y = MAXI (COOR 2 L) ; N = NBEL L ;"
        ));
        close(r.real("Y"), 1e-300, 0.1);
        assert_eq!(r.int("N"), 4);
        let flat = format!("OPTI DIME 2 ELEM SEG2 ; L = {operator} (0. 0.) (1.E30 0.) (2.E30 0.) ;");
        fails(&flat, Mesh);
    }
}

/// In a word, blanks are characters. At the end of an item of a list they only fill it.
#[test]
fn positions_of_blanks_in_words() {
    let r = ok("A = POSI 'a ' 'DANS' 'ab a b' ; B = POSI ' ' 'DANS' 'a b' ; C = POSI 'b ' 'DANS' 'ab ' ;
         D = POSI 'b ' 'DANS' 'ab' ; E = POSI ' A' 'DANS' 'a a' 'NOCA' ; F = POSI 'abc' 'DANS' 'ab' ;
         G = POSI ' ' 'DANS' ' a b ' 'TOUS' ; NG = DIME G ; G3 = EXTR G 3 ; H = POSI 'x' 'DANS' 'İx' 'NOCA' ;
         L = MOTS 'a b' ' ab' 'ab ' ; I = POSI 'ab' 'DANS' L ; J = POSI 'ab ' 'DANS' L ;
         K = POSI ' ab' 'DANS' L ; M = POSI 'A B' 'DANS' L 'NOCA' ;");
    for (name, value) in [
        ("A", 4),
        ("B", 2),
        ("C", 2),
        ("D", 0),
        ("E", 2),
        ("F", 0),
        ("NG", 3),
        ("G3", 5),
        ("H", 2),
        ("I", 3),
        ("J", 3),
        ("K", 2),
        ("M", 1),
    ] {
        assert_eq!(r.int(name), value, "{name}");
    }
    fails("X = POSI '' 'DANS' 'ab' ;", Value);
}

/// Products too small or too large for a double, whose sum is one.
#[test]
fn products_out_of_range_are_summed_exactly() {
    let row = |k: &str, a: &str, b: &str| {
        format!(
            "OPTI DIME 2 ELEM SEG2 ; A = 0. 0. ; B = 1. 0. ; L = MANU SEG2 A B ;
             K = MANU RIGI L (MOTS UX) 'QUEL' (PROG {k} 0. 0.) ;
             X = EXTR (K * ((MANU CHPO A 1 'UX' {a}) ET (MANU CHPO B 1 'UX' {b}))) 'FX' A ;"
        )
    };
    for (k, a, b, value) in [
        ("1.E-162 1.E-162", "2.E-162", "2.E-162", 5e-324),
        ("-1.E-162 -1.E-162", "2.E-162", "2.E-162", -5e-324),
        ("1.E-162 -1.E-162", "2.E-162", "2.E-162", 0.0),
        ("1.E-162 0.", "2.E-162", "0.", 0.0),
        ("1.E200 1.E200", "1.E200", "-1.E200", 0.0),
        ("1.E120 1.E120", "(1.E200 + 1.E185)", "-1.E200", (1e200 + 1e185 - 1e200) * 1e120),
        ("1. 1.E-200", "1.", "1.E-200", 1.0),
    ] {
        assert_eq!(ok(&row(k, a, b)).real("X"), value, "{k} {a} {b}");
    }
    fails(&row("1.E200 1.E200", "1.E200", "1.E200"), Value);
}

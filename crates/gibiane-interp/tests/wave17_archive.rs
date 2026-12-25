//! What Waves 16 and 17 added to `SAUV`/`REST`, together in one file.

mod common;

use common::{Scalars, close, ok};

#[test]
fn viscoplastic_models_share_an_archive_with_arrows_colours_clocks_and_a_filled_envelope() {
    let base = std::env::temp_dir().join(format!("gibiane-wave17-{}", std::process::id()));
    let (first, second) = (format!("{}-1.sauv", base.display()), format!("{}-2.sauv", base.display()));
    let names = "W MO MA CL CB D E T";
    // The filled envelope flows with one law, and the cube beside it with the other.
    let run =
        "TAB = TABL ; TAB.MODELE = MO ; TAB.CARACTERISTIQUES = MA ; TAB.BLOCAGES_MECANIQUES = CL ET CB ;
         TAB.CHARGEMENT = CHAR DIMP (DEPI CB 0.05) (EVOL MANU (PROG 0. 1.) (PROG 0. 1.)) ;
         TAB.TEMPS_CALCULES = PROG 0. 0.5 1. ; PASAPAS TAB ; VI = TAB.VARIABLES_INTERNES.2 ;
         P = MAXI (EXCO VI EPSE) ; Q = MAXI (EXCO VI QQ) ; VOL = MESU W ;
         N = T . 'OPERATEURS' . 'VOLU' . 'APPE' ; TRAC D ; DESS E ;";
    let before = ok(&format!(
        "TEMPS 'ZERO' ; OPTI DIME 3 ELEM CUB8 ;
         B0 = (DROI 1 (0. 0. 0.) (1. 0. 0.)) TRAN 1 (0. 1. 0.) ; V = B0 VOLU TRAN 1 (0. 0. 1.) ;
         V2 = V PLUS (3. 0. 0.) ; S = ENVE V ; OPTI ELEM TET4 ; W = VOLU S ; X = W ET V2 ;
         MP = MODE W MECANIQUE ELASTIQUE ISOTROPE VISCOPLASTIQUE PARFAIT ;
         MC = MODE V2 MECANIQUE ELASTIQUE ISOTROPE VISCOPLASTIQUE CHABOCHE ; MO = MP ET MC ;
         MA = (MATE MP YOUN 1000. NU 0.3 SIGY 1. K 2. N 5.)
              ET (MATE MC YOUN 1000. NU 0.3 SIGY 1. K 2. N 5. A 1.5 C 400. B 100. Q 0.5) ;
         CL = BLOQ UX UY UZ (X POIN PLAN (0. 0. 0.) (1. 0. 0.) (0. 1. 0.) 1.E-6) ;
         CB = BLOQ UZ (X POIN PLAN (0. 0. 1.) (1. 0. 1.) (0. 1. 1.) 1.E-6) ;
         U = MANU CHPO X 3 'UX' 0.1 'UY' 0. 'UZ' 0. ; D = DEFO W U 1. (VECT U 0.5 UX UY UZ ROUG) VERT ;
         E = EVOL ROUG MANU (PROG 0. 1.) (PROG 0. 2.) ; T = TEMPS 'NOEC' ;
         OPTI SAUV '{first}' ; SAUV {names} ; {run}"
    ));
    let after = ok(&format!(
        "OPTI DIME 3 ELEM CUB8 REST '{first}' ; REST ; OPTI SAUV '{second}' ; SAUV {names} ; {run}"
    ));
    let read = |path: &str| std::fs::read_to_string(path).unwrap();
    let (saved, again) = (read(&first), read(&second));
    std::fs::remove_file(&first).unwrap();
    std::fs::remove_file(&second).unwrap();
    // `REST` numbers the nodes anew, which only reorders the values of a field.
    let sorted = |text: &str| {
        let mut words: Vec<String> = text.split_whitespace().map(str::to_owned).collect();
        words.sort();
        words
    };
    assert_eq!(sorted(&saved), sorted(&again));
    for tag in ["DV", "EC"] {
        assert!(saved.split_whitespace().any(|t| t == tag), "{tag}");
    }
    assert!(before.real("P") > 1e-3 && before.real("Q") > 1e-3);
    for name in ["P", "Q"] {
        close(after.real(name), before.real(name), 1e-12);
    }
    close(after.real("VOL"), 1.0, 1e-12);
    // `VOLU TRAN` and `VOLU` of the envelope.
    assert_eq!((before.int("N"), after.int("N")), (2, 2));
}

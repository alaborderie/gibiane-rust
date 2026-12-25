#![allow(dead_code)]

use gibiane_core::{Error, ErrorKind};
use gibiane_interp::{Report, Scalar, run};

/// Runs a program with the echo off and returns its report and output lines.
pub fn listing(source: &str) -> (Report, Vec<String>) {
    let mut lines = Vec::new();
    let report = run(&format!("OPTI ECHO 0 ; {source}"), |l| lines.push(l.to_owned()));
    lines.retain(|l| !l.starts_with(" $ "));
    (report, lines)
}

pub fn ok(source: &str) -> Report {
    let (report, _) = listing(source);
    if let Some(e) = &report.error {
        panic!("{e}\n--- in ---\n{source}");
    }
    report
}

pub fn fails(source: &str, kind: ErrorKind) -> Error {
    let (report, _) = listing(source);
    let e = report.error.unwrap_or_else(|| panic!("no error in: {source}"));
    assert_eq!(e.kind, kind, "{e}\n--- in ---\n{source}");
    e
}

pub trait Scalars {
    fn get(&self, name: &str) -> &Scalar;

    fn real(&self, name: &str) -> f64 {
        match self.get(name) {
            Scalar::Real(v) => *v,
            other => panic!("{name} is {other:?}"),
        }
    }

    fn int(&self, name: &str) -> i64 {
        match self.get(name) {
            Scalar::Int(v) => *v,
            other => panic!("{name} is {other:?}"),
        }
    }

    fn logical(&self, name: &str) -> bool {
        match self.get(name) {
            Scalar::Bool(v) => *v,
            other => panic!("{name} is {other:?}"),
        }
    }

    fn word(&self, name: &str) -> &str {
        match self.get(name) {
            Scalar::Word(v) => v,
            other => panic!("{name} is {other:?}"),
        }
    }
}

impl Scalars for Report {
    fn get(&self, name: &str) -> &Scalar {
        let found = self.scalars.iter().find(|s| s.0 == name);
        &found.unwrap_or_else(|| panic!("no scalar {name}")).1
    }
}

#[track_caller]
pub fn close(got: f64, expected: f64, rtol: f64) {
    let scale = got.abs().max(expected.abs());
    assert!((got - expected).abs() <= rtol * scale, "got {got:e}, expected {expected:e}");
}

/// Block `1 x 2 x 3` with its lower faces at `S`, `FX`, `FY` and upper ones at
/// `H`, `GX`: hexahedra, prisms, pyramids or tetrahedra.
pub fn block(elem: &str) -> String {
    let base = match elem {
        "PRI6" => "TRI3",
        // The sides, the surface and the volume all follow the solid element.
        "CU20" | "TE10" => elem,
        _ => "QUA4",
    };
    let mut out = format!(
        "OPTI DIME 3 ELEM {base} ; A = 0. 0. 0. ; B = 1. 0. 0. ;
         S = (DROI 2 A B) TRAN 2 (0. 2. 0.) ; V = S VOLU 2 TRAN (0. 0. 3.) ;"
    );
    // Each hexahedron is cut from the language, corner by corner.
    let corners = (1..=8).fold(String::new(), |s, i| {
        let [x, y, z] =
            [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]][i - 1]
                .map(f64::from);
        s + &format!("Q{i} = POIN V PROC ((0.5 * (IX + {x:.1})) (IY + {y:.1}) (1.5 * (IZ + {z:.1}))) ;\n")
    });
    let loops = |body: &str| {
        format!(
            "W = VIDE ; NN = 0 ;
             REPE BX 2 ; IX = FLOT (&BX - 1) ; REPE BY 2 ; IY = FLOT (&BY - 1) ; REPE BZ 2 ; IZ = FLOT (&BZ - 1) ;
             {corners} {body} FIN BZ ; FIN BY ; FIN BX ; V = W ;"
        )
    };
    let gather = |list: &[String]| -> String {
        let parts = list
            .iter()
            .map(|e| format!("SI (NN EGA 0) ; W = {e} ; SINON ; W = W ET ({e}) ; FINSI ; NN = NN + 1 ;"));
        parts.collect()
    };
    match elem {
        "TET4" => {
            // Six tetrahedra around the diagonal Q1 Q7 match across faces.
            let ring = [2, 3, 4, 8, 5, 6];
            let cells: Vec<String> =
                (0..6).map(|i| format!("(MANU TET4 Q1 Q{} Q{} Q7)", ring[i], ring[(i + 1) % 6])).collect();
            out += &loops(&gather(&cells));
        }
        "PYR5" => {
            let faces = [[1, 2, 3, 4], [5, 8, 7, 6], [1, 5, 6, 2], [2, 6, 7, 3], [3, 7, 8, 4], [4, 8, 5, 1]];
            let cells: Vec<String> =
                faces.iter().map(|[a, b, c, d]| format!("(MANU PYR5 Q{a} Q{b} Q{c} Q{d} CC)")).collect();
            let centre = "CC = (0.5 * (IX + 0.5)) (IY + 0.5) (1.5 * (IZ + 0.5)) ;";
            out += &loops(&(centre.to_owned() + &gather(&cells)));
        }
        _ => {}
    }
    out = out.replace("W = VIDE ; ", "");
    out + "FX = POIN V PLAN A (0. 1. 0.) (0. 0. 1.) 1.E-6 ; GX = POIN V PLAN B (1. 1. 0.) (1. 0. 1.) 1.E-6 ;
           FY = POIN V PLAN A B (0. 0. 1.) 1.E-6 ; H = POIN V PLAN (0. 0. 3.) (1. 0. 3.) (0. 1. 3.) 1.E-6 ;"
}

pub const SOLIDS: [&str; 6] = ["CUB8", "PRI6", "PYR5", "TET4", "CU20", "TE10"];

//! Files written by `SORT`, `TRAC` and `DESS`, and read by `LIRE`. The full
//! format checks are in `corpus/wave8-io-vis/`.

mod common;

use common::{Scalars, fails, ok};
use gibiane_core::ErrorKind;

const SQUARE: &str = "OPTI DIME 2 ELEM QUA4 ; P0 = 0. 0. ; P1 = 1. 0. ; P2 = 1. 1. ; P3 = 0. 1. ;
    S = MANU QUA4 P0 P1 P2 P3 ; F = MANU CHPO S 'T' 1. ;";

/// A path of its own for this test run.
fn scratch(name: &str) -> String {
    let file = std::env::temp_dir().join(format!("gibiane-io-vis-{}-{name}", std::process::id()));
    file.to_str().unwrap().to_owned()
}

fn read(path: &str) -> String {
    std::fs::read_to_string(path).unwrap()
}

#[test]
fn data_sets_keep_distinct_and_readable_names() {
    let base = scratch("names");
    ok(&format!("{SQUARE} OPTI SORT '{base}' ; SORT VTK S F 'A' F 'A' F '' ; SORT AVS S F 'x,y' ;"));
    let vtk = read(&format!("{base}.vtk"));
    for name in ["A_T", "A_T_2", "CHPOINT3_T"] {
        assert!(vtk.contains(&format!("SCALARS {name} double 1\n")), "{name} in {vtk}");
    }
    assert!(read(&format!("{base}.avs")).contains("\nx_y_T, none\n"));
}

#[test]
fn wedges_keep_their_order() {
    let base = scratch("wedge");
    ok(&format!(
        "OPTI DIME 3 ; A = 0. 0. 0. ; B = 1. 0. 0. ; C = 0. 1. 0. ;
         D = 0. 0. 1. ; E = 1. 0. 1. ; G = 0. 1. 1. ; V = MANU PRI6 A B C D E G ;
         OPTI SORT '{base}' ; SORT VTK V ; SORT AVS V ;"
    ));
    assert!(read(&format!("{base}.vtk")).contains("\n6 0 1 2 3 4 5\n"));
    assert!(read(&format!("{base}.avs")).contains("\n1 1 prism 1 2 3 4 5 6\n"));
}

#[test]
fn lire_reads_back_uneven_columns_and_skips_a_byte_order_mark() {
    let base = scratch("uneven");
    let marked = scratch("bom.csv");
    std::fs::write(&marked, "\u{feff}x\n3\n").unwrap();
    let r = ok(&format!(
        "OPTI SORT '{base}' ; SORT EXCE (PROG 1. 2. 3.) (PROG 4.) 'SEPA' 'ESPA' ;
         T = LIRE 'CSV' 'SEPA' 'ESPA' '{base}.csv' ; N = DIME (T . 'L2') ; A = EXTR (T . 'L2') 1 ;
         U = LIRE 'CSV' '{marked}' ; B = EXTR (U . 'x') 1 ;"
    ));
    assert_eq!((r.int("N"), r.real("A"), r.real("B")), (1, 4.0, 3.0));
}

#[test]
fn drawings_of_fields_points_and_pixels() {
    let (svg, line, png) = (scratch("field.svg"), scratch("seg3.svg"), scratch("field.png"));
    ok(&format!(
        "{SQUARE} OPTI TRAC '{svg}' ; TRAC F S ;
         L = MANU SEG3 P0 (0.5 0.) P1 ; G = MANU CHPO L 'T' 2. ; OPTI TRAC '{line}' ; TRAC G L ;
         OPTI TRAC '{png}' ; TRAC F S ;"
    ));
    let svg = read(&svg);
    assert!(svg.contains("<polygon fill=\"#80ff80\"") && svg.contains("T : 1e0 a 1e0"), "{svg}");
    let line = read(&line);
    assert!(line.contains("<polyline fill=\"none\" stroke=\"#80ff80\""), "{line}");
    assert_eq!(std::fs::read(png).unwrap()[..8], *b"\x89PNG\r\n\x1a\n");
}

#[test]
fn a_flat_curve_of_any_size_stays_on_the_page() {
    let path = scratch("flat.svg");
    ok(&format!("OPTI TRAC '{path}' ; DESS (EVOL MANU (PROG 0. 1.) (PROG 2.E20 2.E20)) ;"));
    let text = read(&path);
    assert!(text.contains("points=\"60.00,300.00 740.00,300.00\""), "{text}");
}

/// The `x,y` pairs of the first polyline of an SVG page.
fn polyline(svg: &str) -> Vec<[f64; 2]> {
    let points = svg.split("<polyline").nth(1).expect(svg).split("points=\"").nth(1).unwrap();
    let points = points.split('"').next().unwrap();
    points
        .split(' ')
        .map(|p| {
            let (x, y) = p.split_once(',').unwrap();
            [x.parse().unwrap(), y.parse().unwrap()]
        })
        .collect()
}

#[test]
fn dess_skips_curves_without_points() {
    let (mixed, empty) = (scratch("mixed.svg"), scratch("empty.svg"));
    let vide = "E = EVOL MANU (PROG) (PROG) ; G = EVOL MANU (PROG 0. 1.) (PROG 0. 1.) ;";
    for curves in ["E G", "G E", "E G E"] {
        ok(&format!("{vide} OPTI TRAC '{mixed}' ; DESS {curves} ;"));
        let svg = read(&mixed);
        assert_eq!(polyline(&svg), [[60.0, 540.0], [740.0, 60.0]], "{svg}");
        assert!(!svg.contains("NaN") && !svg.contains("<circle"), "{svg}");
    }
    fails(&format!("{vide} OPTI TRAC '{empty}' ; DESS E E ;"), ErrorKind::Operand);
    assert!(!std::path::Path::new(&empty).exists());
}

/// Width and height in pixels of the dark pixels of a PNG written by `DESS`,
/// whose data are stored uncompressed.
fn png_extent(path: &str) -> (usize, usize) {
    let bytes = std::fs::read(path).unwrap();
    let (mut at, mut data) = (8, Vec::new());
    while at < bytes.len() {
        let size = u32::from_be_bytes(bytes[at..at + 4].try_into().unwrap()) as usize;
        if &bytes[at + 4..at + 8] == b"IDAT" {
            data.extend_from_slice(&bytes[at + 8..at + 8 + size]);
        }
        at += 12 + size;
    }
    let (mut at, mut raw) = (2, Vec::new());
    loop {
        let size = u16::from_le_bytes([data[at + 1], data[at + 2]]) as usize;
        raw.extend_from_slice(&data[at + 5..at + 5 + size]);
        if data[at] & 1 == 1 {
            break;
        }
        at += 5 + size;
    }
    let row = raw.len() / 600;
    let channels = (row - 1) / 800;
    let drawn: Vec<(usize, usize)> = (0..600)
        .flat_map(|y| (0..800).map(move |x| (x, y)))
        .filter(|&(x, y)| raw[y * row + 1 + x * channels..][..3] != [255, 255, 255])
        .collect();
    let span = |v: Vec<usize>| v.iter().max().unwrap() - v.iter().min().unwrap() + 1;
    (span(drawn.iter().map(|p| p.0).collect()), span(drawn.iter().map(|p| p.1).collect()))
}

#[test]
fn a_unit_segment_far_from_zero_keeps_its_width() {
    let (svg, ps, png) = (scratch("far.svg"), scratch("far.ps"), scratch("far.png"));
    ok(&format!(
        "E = EVOL MANU (PROG 0. 1.) (PROG 1.E9 1.E9) ;
         OPTI TRAC '{svg}' ; DESS E ; OPTI TRAC '{ps}' ; DESS E ; OPTI TRAC '{png}' ; DESS E ;"
    ));
    assert_eq!(polyline(&read(&svg)), [[60.0, 300.0], [740.0, 300.0]]);
    assert!(read(&ps).contains("newpath 60.00 300.00 moveto 740.00 300.00 lineto stroke"));
    assert_eq!(png_extent(&png), (681, 1));
}

#[test]
fn a_point_near_the_largest_number_projects_to_finite_coordinates() {
    for extension in ["svg", "ps", "png"] {
        let path = scratch(&format!("huge.{extension}"));
        ok(&format!(
            "OPTI DIME 3 ; P = 1.E308 1.E308 1.E308 ; Q = 0. 0. 0. ; L = MANU SEG2 Q P ;
             OPTI TRAC '{path}' ; TRAC L ;"
        ));
        if extension == "png" {
            let (width, height) = png_extent(&path);
            assert!(height > 400, "{width} x {height}");
        } else {
            let text = read(&path);
            assert!(!text.contains("NaN") && !text.contains("inf"), "{text}");
        }
    }
}

#[test]
fn headers_that_differ_by_blanks_come_back_from_lire() {
    for separator in ["VIRG", "PVIR", "TABU", "ESPA"] {
        let base = scratch(&format!("trim-{separator}"));
        let r = ok(&format!(
            "A = EVOL MANU 'X' (PROG 1.) ' X' (PROG 2.) ;
             OPTI SORT '{base}' ; SORT EXCE A 'SEPA' '{separator}' ;
             T = LIRE 'CSV' 'SEPA' '{separator}' '{base}.csv' ; N = DIME T ;"
        ));
        assert_eq!(r.int("N"), 2, "{separator}");
    }
}

#[test]
fn quoted_empty_words_are_not_an_empty_list_of_numbers() {
    let file = scratch("empty-words.csv");
    std::fs::write(&file, "w\n\"\"\n\"\"\n").unwrap();
    for separator in ["VIRG", "ESPA"] {
        let base = scratch(&format!("empty-words-{separator}"));
        let r = ok(&format!(
            "T = LIRE 'CSV' 'SEPA' '{separator}' '{file}' ; N = DIME (T . 'w') ; K = TYPE (T . 'w') ;
             OPTI SORT '{base}' ; SORT EXCE (MOTS '' '') 'SEPA' '{separator}' ;
             U = LIRE 'CSV' 'SEPA' '{separator}' '{base}.csv' ; M = DIME (U . 'L1') ; J = TYPE (U . 'L1') ;"
        ));
        assert_eq!((r.int("N"), r.int("M")), (2, 2), "{separator}");
        assert_eq!((r.word("K").trim(), r.word("J").trim()), ("LISTMOTS", "LISTMOTS"), "{separator}");
    }
}

/// The `x y` pairs of every path of a PostScript page.
fn ps_points(ps: &str) -> Vec<[f64; 2]> {
    let mut out = Vec::new();
    for line in ps.lines() {
        let words: Vec<&str> = line.split_whitespace().collect();
        for w in words.windows(3).filter(|w| w[2] == "moveto" || w[2] == "lineto") {
            if !w[1].starts_with('(') && !line.ends_with("show") {
                out.push([w[0].parse().unwrap(), w[1].parse().unwrap()]);
            }
        }
    }
    out
}

/// An axis that varies by less than the rounding noise is drawn flat, in the
/// middle of the page: what is left of its differences is never scaled.
#[test]
fn an_axis_flat_to_rounding_noise_is_centred() {
    let dess = |x: &str, y: &str| format!("E = EVOL MANU (PROG {x}) (PROG {y}) ;");
    // A mesh whose height is noise, next to a width far smaller still.
    let trac = "OPTI DIME 2 ; E = MANU SEG2 (0. 1.E9) (1.E-8 1000000000.0000001) ;";
    let cases = [
        ("y", dess("0. 1.E-8", "1.E9 1.0000000000000001E9"), "DESS", [[60.0, 300.0], [740.0, 300.0]]),
        ("huge", dess("0. 1.E-20", "1.E308 1.0000000000000002E308"), "DESS", [[60.0, 300.0], [740.0, 300.0]]),
        ("x", dess("1.E9 1.0000000000000001E9", "0. 1.E-8"), "DESS", [[400.0, 540.0], [400.0, 60.0]]),
        (
            "xy",
            dess("1.E308 1.0000000000000002E308", "1.E9 1.0000000000000001E9"),
            "DESS",
            [[400.0, 300.0]; 2],
        ),
        ("trac", trac.to_owned(), "TRAC", [[60.0, 300.0], [740.0, 300.0]]),
    ];
    for (name, source, operator, wanted) in cases {
        let [svg, ps, png] = ["svg", "ps", "png"].map(|e| scratch(&format!("noise-{name}.{e}")));
        ok(&format!(
            "{source} OPTI TRAC '{svg}' ; {operator} E ; OPTI TRAC '{ps}' ; {operator} E ;
             OPTI TRAC '{png}' ; {operator} E ;"
        ));
        let text = read(&svg);
        let (width, height) = png_extent(&png);
        if wanted[0] == wanted[1] {
            // A curve reduced to one point is a dot.
            assert!(text.contains("<circle cx=\"400.00\" cy=\"300.00\""), "{name}: {text}");
            assert_eq!((width, height), (4, 4), "{name}");
            assert!(read(&ps).contains("400.00 300.00 2 0 360 arc"), "{name}");
        } else {
            assert_eq!(polyline(&text), wanted, "{name}");
            // PostScript counts `y` upwards.
            assert_eq!(ps_points(&read(&ps)), wanted.map(|[x, y]| [x, 600.0 - y]), "{name}");
            let size = |k: usize| (wanted[0][k] - wanted[1][k]).abs() as usize + 1;
            assert_eq!((width, height), (size(0), size(1)), "{name}");
        }
    }
}

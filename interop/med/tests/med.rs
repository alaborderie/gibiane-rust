//! Files on disk: third-party ones, damaged ones, and round trips.

use gibiane_core::ElemKind;
use gibiane_interp::med::{Block, Codec, Document, Field, Part, Support, install};
use gibiane_interp::{Report, Scalar, run};
use gibiane_med::Hdf5;
use hdf5::File;
use std::path::PathBuf;

const STEP: &str = "ENS_MAA/M/-0000000000000000001-0000000000000000001";
const VALUES: &str = "CHA/F/0000000000000000000100000000000000000001/NOE/PROFIL_1";

fn third_party(name: &str) -> String {
    format!("{}/../../corpus/med/third-party/{name}", env!("CARGO_MANIFEST_DIR"))
}

/// A path of this test in the build directory, with nothing there yet.
fn scratch(name: &str) -> String {
    let path = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("{}-{name}.med", std::process::id()));
    let _ = std::fs::remove_file(&path);
    path.to_str().unwrap().to_owned()
}

fn program(source: &str) -> Report {
    install(&Hdf5);
    run(source, |_| {})
}

fn real(report: &Report, name: &str) -> f64 {
    assert!(report.error.is_none(), "{:?}", report.error);
    match report.scalars.iter().find(|s| s.0 == name) {
        Some((_, Scalar::Real(v))) => *v,
        other => panic!("{name}: {other:?}"),
    }
}

fn integer(report: &Report, name: &str) -> i64 {
    assert!(report.error.is_none(), "{:?}", report.error);
    match report.scalars.iter().find(|s| s.0 == name) {
        Some((_, Scalar::Int(v))) => *v,
        other => panic!("{name}: {other:?}"),
    }
}

/// Two triangles and a segment, with a field on two of the four nodes, one on
/// the elements and one at the nodes of the triangles.
fn sample() -> Document {
    let part = |support, profile, values: &[&[f64]]| Part {
        support,
        profile,
        values: values.iter().map(|v| v.to_vec()).collect(),
    };
    let field = |name: &str, components: &[&str], parts| Field {
        name: name.into(),
        components: components.iter().map(|c| c.to_string()).collect(),
        parts,
    };
    Document {
        mesh: "M".into(),
        dim: 2,
        coords: vec![0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0],
        blocks: vec![
            Block { kind: ElemKind::Seg2, conn: vec![0, 1], groups: vec![] },
            Block { kind: ElemKind::Tri3, conn: vec![0, 1, 2, 0, 2, 3], groups: vec![] },
        ],
        fields: vec![
            field(
                "F",
                &["UX", "UY"],
                vec![part(Support::Nodes, Some(vec![1, 3]), &[&[1.0, 2.0], &[3.0, 4.0]])],
            ),
            field(
                "G",
                &["SCAL"],
                vec![
                    part(Support::Cells(ElemKind::Seg2), None, &[&[5.0]]),
                    part(Support::Cells(ElemKind::Tri3), None, &[&[6.0, 7.0]]),
                ],
            ),
            field(
                "H",
                &["SCAL"],
                vec![part(Support::CellNodes(ElemKind::Tri3), None, &[&[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]])],
            ),
        ],
        ..Document::default()
    }
}

#[test]
fn a_document_survives_a_file() {
    let path = scratch("round");
    Hdf5.write(&path, &sample()).unwrap();
    assert_eq!(Hdf5.read(&path).unwrap(), sample());
}

#[test]
fn an_existing_file_is_left_alone() {
    let path = scratch("kept");
    std::fs::write(&path, "precieux").unwrap();
    assert!(Hdf5.write(&path, &sample()).unwrap_err().contains("existe deja"));
    assert_eq!(std::fs::read_to_string(&path).unwrap(), "precieux");
}

#[test]
fn a_failed_write_leaves_no_file() {
    let path = scratch("partial");
    let mut document = sample();
    document.fields[0].components = vec!["C".into(); 256];
    assert!(Hdf5.write(&path, &document).is_err());
    assert!(!std::path::Path::new(&path).exists());
}

/// Written by code_aster 13.6: the node group `Left` is held, `Right` is moved
/// by 1 in each direction, and the energy at the nodes is uniform.
#[test]
fn reads_a_code_aster_result() {
    let r = program(&format!(
        "OPTI DIME 3 ; T = LIRE 'MED' '{}' ; U = T . 'resu____DEPL' ;
         A = MAXI (ABS (REDU U (T . 'Left'))) ; B = MINI (REDU U (T . 'Right')) ; C = MAXI U ;
         X = MINI (COOR (T . 'Right') 1) ; Y = MAXI (COOR (T . 'Left') 1) ;
         E = CHAN 'CHPO' (T . 'resu____ENEL_ELNO') ; F = MAXI E ;",
        third_party("box.med")
    ));
    assert_eq!([real(&r, "A"), real(&r, "B"), real(&r, "C")], [0.0, 1.0, 1.0]);
    assert_eq!([real(&r, "X"), real(&r, "Y")], [1.0, 0.0]);
    assert!((real(&r, "F") - 4_550.399_056_264_99).abs() < 1e-9);
    assert!(r.warnings.iter().any(|w| w.contains("numeros optionnels")), "{:?}", r.warnings);
}

/// Written by MEDCoupling 9.15 in MED 4.2 with 64 bit integers. The field is
/// x + 10 y + 100 z at the nodes of a HEXA8 and a TETRA4.
#[test]
fn reads_a_medcoupling_field_at_the_nodes_of_elements() {
    let r = program(&format!(
        "OPTI DIME 3 ; T = LIRE 'MED' '{}' ; M = T . 'mesh' ;
         X = (COOR M 1) + (10. * (COOR M 2)) + (100. * (COOR M 3)) ;
         D = MAXI (ABS (X - (CHAN 'CHPO' (T . 'T')))) ; H = MAXI X ;",
        third_party("elno_medcoupling.med")
    ));
    assert_eq!([real(&r, "D"), real(&r, "H")], [0.0, 111.0]);
}

/// SALOME wrote this mesh with a group of nodes and a group of elements that
/// share a name, which a TABLE cannot hold.
#[test]
fn reads_a_salome_mesh_up_to_its_ambiguous_names() {
    let document = Hdf5.read(&third_party("cylinder.med")).unwrap();
    let sizes: Vec<_> = document.blocks.iter().map(|b| (b.kind, b.conn.len() / b.kind.nodes())).collect();
    let expected = [
        (ElemKind::Pyr5, 18),
        (ElemKind::Qua4, 18),
        (ElemKind::Seg2, 17),
        (ElemKind::Tet4, 63),
        (ElemKind::Tri3, 4),
    ];
    assert_eq!((document.coords.len(), &sizes[..]), (99, &expected[..]));
    let r = program(&format!("OPTI DIME 3 ; T = LIRE 'MED' '{}' ;", third_party("cylinder.med")));
    assert!(r.error.unwrap().message.contains("deux objets nommes 'Top'"));
    assert_eq!(r.nodes, 33);
}

#[test]
fn refuses_what_it_cannot_hold() {
    let set = |f: &File, at: &str, name: &str, value: i32| {
        f.group(at).unwrap().attr(name).unwrap().write_scalar(&value).unwrap();
    };
    type Damage<'a> = Box<dyn Fn(&File) + 'a>;
    let cases: Vec<(&str, &str, Damage)> = vec![
        ("version", "version MED 2.0", Box::new(|f| set(f, "INFOS_GENERALES", "MAJ", 2))),
        ("structured", "maillage structure", Box::new(|f| set(f, "ENS_MAA/M", "TYP", 1))),
        ("polar", "repere non cartesien", Box::new(|f| set(f, "ENS_MAA/M", "REP", 1))),
        ("space", "COO : 8 valeurs", Box::new(|f| set(f, "ENS_MAA/M", "ESP", 3))),
        ("integers", "type de valeurs MED 24", Box::new(|f| set(f, "CHA/F", "TYP", 24))),
        (
            "gauss",
            "points de Gauss",
            Box::new(|f| {
                let at = "CHA/G/0000000000000000000100000000000000000001/MAI.TR3/MED_NO_PROFILE_INTERNAL";
                set(f, at, "NGA", 3);
            }),
        ),
        ("count", "incoherent avec le maillage", Box::new(|f| set(f, VALUES, "NBR", 5))),
        ("root", "JOINTS dans /", Box::new(|f| drop(f.create_group("JOINTS").unwrap()))),
        ("two meshes", "maillage : 2 trouves", Box::new(|f| drop(f.create_group("ENS_MAA/N").unwrap()))),
        ("two steps", "pas de calcul : 2 trouves", Box::new(|f| drop(f.create_group("CHA/F/2").unwrap()))),
        (
            "kind",
            "MED P13 non pris en charge",
            Box::new(|f| {
                drop(f.create_group(&format!("{STEP}/MAI/P13")).unwrap());
            }),
        ),
        (
            "faces",
            "FAC dans le maillage",
            Box::new(|f| drop(f.create_group(&format!("{STEP}/FAC")).unwrap())),
        ),
        ("link", "lien CHA2", Box::new(|f| f.link_soft("/CHA", "CHA2").unwrap())),
        (
            "family",
            "famille -4 absente",
            Box::new(|f| {
                let at = f.group(&format!("{STEP}/MAI/TR3")).unwrap();
                at.new_dataset::<i32>().shape(2).create("FAM").unwrap().write_raw(&[0, -4]).unwrap();
            }),
        ),
        (
            "node zero",
            "numero 0 invalide",
            Box::new(|f| {
                f.dataset(&format!("{STEP}/MAI/SE2/NOD")).unwrap().write_raw(&[0, 1]).unwrap();
            }),
        ),
        (
            "node far",
            "connectivite SEG2 incoherente",
            Box::new(|f| {
                f.dataset(&format!("{STEP}/MAI/SE2/NOD")).unwrap().write_raw(&[1, 9]).unwrap();
            }),
        ),
        (
            "profile far",
            "champ F incoherent",
            Box::new(|f| {
                f.dataset("PROFILS/PROFIL_1/PFL").unwrap().write_raw(&[1, 9]).unwrap();
            }),
        ),
        (
            "profile twice",
            "champ F incoherent",
            Box::new(|f| {
                f.dataset("PROFILS/PROFIL_1/PFL").unwrap().write_raw(&[2, 2]).unwrap();
            }),
        ),
        (
            "coordinate",
            "coordonnee non finie",
            Box::new(|f| {
                f.dataset(&format!("{STEP}/NOE/COO")).unwrap().write_raw(&[f64::NAN; 8]).unwrap();
            }),
        ),
        ("missing", "groupe INFOS_GENERALES absent", Box::new(|f| f.unlink("INFOS_GENERALES").unwrap())),
    ];
    for (name, message, damage) in cases {
        let path = scratch(name);
        Hdf5.write(&path, &sample()).unwrap();
        let file = File::open_rw(&path).unwrap();
        damage(&file);
        file.close().unwrap();
        let error = program(&format!("OPTI DIME 2 ; T = LIRE 'MED' '{path}' ;")).error;
        let error = error.unwrap_or_else(|| panic!("{name}: accepted"));
        assert!(error.message.contains(message), "{name}: {error}");
    }
    let path = scratch("text");
    std::fs::write(&path, "GIBIANE-RUST MED-TEXT 1").unwrap();
    assert!(Hdf5.read(&path).is_err());
    let gauss =
        program(&format!("OPTI DIME 3 ; T = LIRE 'MED' '{}' ;", third_party("gauss_medcoupling.med")));
    assert!(gauss.error.unwrap().message.contains("points de Gauss"));
}

/// Copies a third-party file, then changes the copy.
fn damaged(source: &str, name: &str, damage: impl Fn(&File)) -> String {
    let path = scratch(name);
    std::fs::write(&path, std::fs::read(third_party(source)).unwrap()).unwrap();
    let file = File::open_rw(&path).unwrap();
    damage(&file);
    file.close().unwrap();
    path
}

/// Reads `path`, counts the nodes and elements, writes the mesh again.
fn reexport(path: &str, mesh: &str, dim: usize, name: &str) -> (i64, i64, Document) {
    let out = scratch(name);
    let r = program(&format!(
        "OPTI DIME {dim} ; T = LIRE 'MED' '{path}' ; M = T . '{mesh}' ; N = NBNO M ; E = NBEL M ;
         OPTI 'SORT' '{out}' ; SORT 'MED' M ;"
    ));
    let counts = (integer(&r, "N"), integer(&r, "E"));
    (counts.0, counts.1, Hdf5.read(&out).unwrap())
}

#[test]
fn keeps_the_nodes_that_no_element_uses() {
    let source = "elno_medcoupling.med";
    let cells = "ENS_MAA/mesh/-0000000000000000001-0000000000000000001/MAI";
    let drop_tetrahedra = |f: &File| {
        f.unlink("CHA").unwrap();
        f.unlink(&format!("{cells}/TE4")).unwrap();
    };
    let path = damaged(source, "orphans", drop_tetrahedra);
    let before = Hdf5.read(&path).unwrap();
    let (nodes, elements, after) = reexport(&path, "mesh", 3, "orphans-out");
    // One HEXA8 and the four nodes of the tetrahedron as points.
    assert_eq!((nodes, elements), (12, 5));
    assert_eq!(after.coords.len(), before.coords.len());
    assert_eq!(after.blocks.len(), 1);
    assert_eq!((after.blocks[0].kind, after.blocks[0].conn.len()), (ElemKind::Cub8, 8));

    let path = damaged(source, "bare", |f| {
        f.unlink("CHA").unwrap();
        f.unlink(cells).unwrap();
    });
    let before = Hdf5.read(&path).unwrap();
    let (nodes, elements, after) = reexport(&path, "mesh", 3, "bare-out");
    assert_eq!((nodes, elements), (12, 12));
    assert_eq!((after.coords, after.blocks), (before.coords, vec![]));

    let (nodes, elements, after) = reexport(&third_party(source), "mesh", 3, "full-out");
    assert_eq!((nodes, elements, after.coords.len()), (12, 2, 36));
}

/// A real point element stays one beside the bare nodes, also after `INVE` and
/// `ET`, and fields at the nodes and on the elements keep their values.
#[test]
fn a_point_element_is_not_a_bare_node() {
    let mut document = sample();
    document.coords.extend([2.0, 0.0, 3.0, 0.0]);
    document.blocks.insert(0, Block { kind: ElemKind::Poi1, conn: vec![4], groups: vec![] });
    document.fields.truncate(2);
    document.fields[0].parts[0].profile = Some(vec![1, 5]);
    document.fields[1]
        .parts
        .insert(0, Part { support: Support::Cells(ElemKind::Poi1), profile: None, values: vec![vec![8.0]] });
    let (path, out, reversed) = (scratch("points"), scratch("points-out"), scratch("points-reversed"));
    Hdf5.write(&path, &document).unwrap();
    let r = program(&format!(
        "OPTI DIME 2 ; T = LIRE 'MED' '{path}' ; M = T . 'M' ; M = M ET M ;
         N = NBNO M ; OPTI 'SORT' '{out}' ; SORT 'MED' M (T . 'F') 'F' (T . 'G') 'G' ;
         OPTI 'SORT' '{reversed}' ; SORT 'MED' (INVE M) ;"
    ));
    assert_eq!(integer(&r, "N"), 6);
    let turned = Hdf5.read(&reversed).unwrap();
    assert_eq!((turned.coords.len(), turned.blocks.len(), turned.blocks[0].conn.len()), (12, 3, 1));
    let after = Hdf5.read(&out).unwrap();
    assert_eq!(after.coords.len(), 12);
    let kinds: Vec<_> = after.blocks.iter().map(|b| (b.kind, b.conn.len() / b.kind.nodes())).collect();
    assert_eq!(kinds, [(ElemKind::Poi1, 1), (ElemKind::Seg2, 1), (ElemKind::Tri3, 2)]);
    let values = |d: &Document, field: usize| -> Vec<f64> {
        let mut all: Vec<f64> = d.fields[field].parts.iter().flat_map(|p| p.values.concat()).collect();
        all.sort_by(f64::total_cmp);
        all
    };
    assert_eq!(values(&after, 0), values(&document, 0));
    assert_eq!(values(&after, 1), values(&document, 1));
}

#[test]
fn refuses_unknown_content_beside_known_content() {
    let stray = |f: &File, at: &str| {
        f.group(at).unwrap().new_dataset::<i32>().shape(1).create("UNKNOWN").unwrap();
    };
    let step = "CHA/F/0000000000000000000100000000000000000001";
    let groups = [
        "/".to_owned(),
        "INFOS_GENERALES".to_owned(),
        "ENS_MAA".to_owned(),
        "ENS_MAA/M".to_owned(),
        STEP.to_owned(),
        format!("{STEP}/NOE"),
        format!("{STEP}/MAI"),
        format!("{STEP}/MAI/TR3"),
        "FAS".to_owned(),
        "FAS/M".to_owned(),
        "FAS/M/FAMILLE_ZERO".to_owned(),
        "CHA".to_owned(),
        "CHA/F".to_owned(),
        step.to_owned(),
        format!("{step}/NOE"),
        VALUES.to_owned(),
        "PROFILS".to_owned(),
        "PROFILS/PROFIL_1".to_owned(),
    ];
    for (i, at) in groups.iter().enumerate() {
        let path = scratch(&format!("stray-{i}"));
        Hdf5.write(&path, &sample()).unwrap();
        let file = File::open_rw(&path).unwrap();
        stray(&file, at);
        file.close().unwrap();
        assert!(Hdf5.read(&path).is_err(), "UNKNOWN accepted in {at}");
    }
    // A known name that is a group could hide anything.
    for name in ["NUM", "NOM", "FAM"] {
        let path = scratch(&format!("nested-{name}"));
        Hdf5.write(&path, &sample()).unwrap();
        let file = File::open_rw(&path).unwrap();
        file.create_group(&format!("{STEP}/NOE/{name}/UNKNOWN")).unwrap();
        file.close().unwrap();
        assert!(Hdf5.read(&path).unwrap_err().contains("non pris en charge"), "{name}");
    }
    let path = damaged("gauss_medcoupling.med", "stray-gauss", |f| {
        let name = f.group("GAUSS").unwrap().member_names().unwrap().remove(0);
        stray(f, &format!("GAUSS/{name}"));
    });
    assert!(Hdf5.read(&path).unwrap_err().contains("UNKNOWN dans GAUSS"));
}

/// Extreme values in 64 bit integers are refused, not overflowed. The tests run
/// with overflow checks in debug builds.
#[test]
fn refuses_extreme_integers() {
    let wide = |f: &File, at: &str, value: i64| {
        let size = f.dataset(at).map_or(1, |d| d.size());
        let mut all = vec![1_i64; size];
        all[0] = value;
        let _ = f.unlink(at);
        f.new_dataset::<i64>().shape(size).create(at).unwrap().write_raw(&all).unwrap();
    };
    let attribute = |f: &File, at: &str, name: &str, value: i64| {
        let at = f.group(at).unwrap();
        at.delete_attr(name).unwrap();
        at.new_attr::<i64>().create(name).unwrap().write_scalar(&value).unwrap();
    };
    for value in [i64::MIN, -1, 0, i64::MAX] {
        let at = "ENS_MAA/mesh/-0000000000000000001-0000000000000000001/MAI";
        for array in ["HE8/NOD", "TE4/NOD"] {
            let path =
                damaged("elno_medcoupling.med", "wide-nod", |f| wide(f, &format!("{at}/{array}"), value));
            assert!(
                Hdf5.read(&path).map_or(true, |d| d.blocks.iter().all(|b| b.conn.iter().all(|&n| n < 12)))
            );
            let r = program(&format!("OPTI DIME 3 ; T = LIRE 'MED' '{path}' ;"));
            assert!(r.error.is_some(), "{array} = {value}: accepted");
        }
        for array in ["PROFILS/PROFIL_1/PFL".to_owned(), format!("{STEP}/MAI/TR3/FAM")] {
            let path = scratch("wide-array");
            Hdf5.write(&path, &sample()).unwrap();
            let file = File::open_rw(&path).unwrap();
            wide(&file, &array, value);
            file.close().unwrap();
            let r = program(&format!("OPTI DIME 2 ; T = LIRE 'MED' '{path}' ;"));
            assert!(r.error.is_some(), "{array} = {value}: accepted");
        }
        let attributes = [
            ("INFOS_GENERALES", "MAJ"),
            ("ENS_MAA/M", "ESP"),
            ("CHA/F", "NCO"),
            ("CHA/F", "TYP"),
            (VALUES, "NBR"),
            (VALUES, "NGA"),
            ("PROFILS/PROFIL_1", "NBR"),
        ];
        for (at, name) in attributes {
            let path = scratch("wide-attribute");
            Hdf5.write(&path, &sample()).unwrap();
            let file = File::open_rw(&path).unwrap();
            attribute(&file, at, name, value);
            file.close().unwrap();
            assert!(Hdf5.read(&path).is_err(), "{at} {name} = {value}: accepted");
        }
    }
}

/// The writer keeps no group: adds one as a family of nodes of the mesh `M`.
fn add_node_group(path: &str, group: &str, members: &[usize], nodes: usize) {
    let file = File::open_rw(path).unwrap();
    let family = file.create_group("FAS/M/NOEUD").unwrap().create_group("F1").unwrap();
    family.new_attr::<i32>().create("NUM").unwrap().write_scalar(&1).unwrap();
    let held = family.create_group("GRO").unwrap();
    held.new_attr::<i32>().create("NBR").unwrap().write_scalar(&1).unwrap();
    let mut name = [0_i8; 80];
    group.bytes().zip(&mut name).for_each(|(from, to)| *to = from as i8);
    held.new_dataset::<[i8; 80]>().shape(1).create("NOM").unwrap().write_raw(&[name]).unwrap();
    let numbers: Vec<i32> = (0..nodes).map(|n| i32::from(members.contains(&n))).collect();
    let at = file.group(&format!("{STEP}/NOE")).unwrap();
    at.new_dataset_builder().with_data(&numbers).create("FAM").unwrap();
    file.close().unwrap();
}

/// No selection or transformation turns a bare node into a `PO1` element, or a
/// `PO1` element into a bare node. The file has six nodes: a `PO1` on the fifth,
/// none on the sixth. `NBEL` counts that one too: 1 `PO1`, 1 `SE2`, 2 `TR3`, 1.
#[test]
fn selections_keep_bare_nodes_and_point_elements_apart() {
    let mut document = sample();
    document.coords.extend([2.0, 0.0, 3.0, 0.0]);
    document.blocks.insert(0, Block { kind: ElemKind::Poi1, conn: vec![4], groups: vec![] });
    document.fields.clear();
    let path = scratch("selections");
    Hdf5.write(&path, &document).unwrap();
    add_node_group(&path, "G", &[4, 5], 6);
    let saved = scratch("selections-sauv");

    // The program, then the nodes, elements and `PO1` elements of `R`.
    let restored = format!("OPTI 'SAUV' '{saved}' ; SAUV M ; OPTI 'REST' '{saved}' ; REST ; R = M ;");
    let cases: &[(&str, i64, i64, usize)] = &[
        ("R = M ;", 6, 5, 1),
        ("R = M ET M ;", 6, 5, 1),
        // By rank: the bare node is the last element, the `PO1` the first.
        ("P = ELEM M 5 ; R = M ET P ;", 6, 5, 1),
        ("P = ELEM M 5 ; R = (M DIFF P) ET P ;", 6, 5, 1),
        ("P = ELEM M 1 ; R = (M DIFF P) ET P ;", 6, 5, 1),
        ("R = ELEM M 5 ;", 1, 1, 0),
        ("R = ELEM M 1 ;", 1, 1, 1),
        ("R = ELEM M (LECT 1 5) ;", 2, 2, 1),
        ("R = M ET (ELEM M 'POI1') ;", 6, 5, 1),
        ("R = ELEM M 'POI1' ;", 2, 2, 1),
        ("R = (M DIFF (ELEM M 'TRI3')) ET (ELEM M 'TRI3') ;", 6, 5, 1),
        ("R = ELEM M 'APPU' 'LARG' M ;", 6, 5, 1),
        ("R = M COUL 'ROUG' ;", 6, 5, 1),
        ("R = INVE M ;", 6, 5, 1),
        ("R = M PLUS (0. 1.) ;", 6, 5, 1),
        ("R = CHAN M 'LINE' ;", 6, 5, 1),
        // The four corners of the triangles become point elements, on request.
        ("R = CHAN M 'POI1' ;", 6, 6, 5),
        ("R = CHAN (ELEM M 'POI1') 'POI1' ;", 2, 2, 1),
        ("P = POIN M 'DROI' (0. 0.) (1. 0.) 0.1 ; R = M ET (ELEM P 'POI1') ;", 6, 7, 3),
        ("R = POIN (ELEM M 'POI1') 'DROI' (0. 0.) (1. 0.) 0.1 ;", 2, 2, 1),
        // The group of nodes holds both.
        ("R = T . 'G' ;", 2, 2, 1),
        ("R = M ET (T . 'G') ;", 6, 5, 1),
        (&restored, 6, 5, 1),
    ];
    for (i, &(body, nodes, elements, points)) in cases.iter().enumerate() {
        let out = scratch(&format!("selections-{i}"));
        let r = program(&format!(
            "OPTI DIME 2 ; T = LIRE 'MED' '{path}' ; M = T . 'M' ; {body}
             N = NBNO R ; E = NBEL R ; OPTI 'SORT' '{out}' ; SORT 'MED' R ;"
        ));
        assert_eq!((integer(&r, "N"), integer(&r, "E")), (nodes, elements), "{body}");
        let after = Hdf5.read(&out).unwrap();
        let written =
            after.blocks.iter().filter(|b| b.kind == ElemKind::Poi1).map(|b| b.conn.len()).sum::<usize>();
        assert_eq!((after.coords.len() as i64, written), (2 * nodes, points), "{body}");
    }
}

/// Elements MED has no agreed order for here: nothing is written.
#[test]
fn refuses_the_elements_without_a_med_order() {
    let solid = "OPTI DIME 3 ELEM QUA4 ; A = 0. 0. 0. ; B = 1. 0. 0. ; S = (DROI 1 A B) TRAN 1 (0. 1. 0.) ;
                 T = S PLUS (0. 0. 1.) ; OPTI ELEM CUB8 ; V = S VOLU 1 T ;";
    for (mesh, name) in [("CHAN QUAF V", "CU27"), ("CHAN QUAF S", "QUA9"), ("LIAI 1.5 S T", "LIA4")] {
        let path = scratch(name);
        let r = program(&format!("{solid} M = {mesh} ; OPTI SORT '{path}' ; SORT MED M ;"));
        let error = r.error.expect(name).to_string();
        assert!(error.contains(&format!("SORT MED : elements {name}")), "{error}");
        assert!(!std::path::Path::new(&path).exists());
    }
}

//! `SAUV` and `REST`: named objects in a self-contained text file.
//!
//! The file is a sequence of blank-separated tokens. Points are numbered inside
//! the file and created anew on restore, with their coordinates and density.
//! Tables are written once and referred to by number, so shared and recursive
//! tables keep their shape. Procedures are not saved.

use super::{file_error, named};
use crate::eval::Interp;
use crate::ops::mesh::is_color;
use crate::ops::text;
use gibiane_core::ast::Expr;
use gibiane_core::matrix::{self, Constraint, ElementBlock, Sense, StiffBlock};
use gibiane_core::{
    Arrows, Base, Behaviour, Curve, Decimal, ElemField, ElemKind, Error, ErrorKind, Evolution, FieldZone,
    Key, Load, Mesh, Model, ModelZone, Nature, NodeField, NodeId, Options, Physics, PlotDevice, Points, Real,
    Result, Shape, SortFormat, Source, Space, Species, Stiffness, StiffnessKind, Table, Value, Zone,
};
use std::cell::RefCell;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fmt::Write as _;
use std::rc::Rc;

/// `OPTI RESO ITERATIVE` and `OPTI PREC` among the named options of a `CONFIGUR`.
const ITERATIVE: (&str, &str) = ("RESO", "ITERATIVE");
const PRECISION: &str = "PREC";

const HEADER: &str = "GIBIANE-SAUV-2";
/// Files without behaviours, unilateral conditions and material curves.
const FIRST_HEADER: &str = "GIBIANE-SAUV-1";
/// Kind number of a zone of loose points. Older readers reject it rather than
/// restore those points as elements.
const LOOSE_POINTS: usize = 100;
/// Deepest nesting of objects, so that a hostile file cannot exhaust the stack.
const MAX_DEPTH: usize = 100;

/// Where a number comes from, in the file.
const EXACT: u8 = 0;
const FORMER: u8 = 1;
const COMPUTED: u8 = 2;

/// Number that stands for a variant in the file.
trait Code: Copy {
    fn code(self) -> usize;
    fn from_code(code: usize) -> Option<Self>;
}

/// Both directions come from one list, and a variant missing from it does not
/// compile. Numbers already in use must never change: saved files hold them.
macro_rules! codes {
    ($($kind:ident { $($variant:ident = $code:literal),* $(,)? })*) => {$(
        impl Code for $kind {
            fn code(self) -> usize {
                match self { $(Self::$variant => $code),* }
            }

            fn from_code(code: usize) -> Option<Self> {
                match code { $($code => Some(Self::$variant),)* _ => None }
            }
        }
    )*};
}

codes! {
    ElemKind {
        Poi1 = 0, Seg2 = 1, Seg3 = 2, Tri3 = 3, Tri6 = 4, Qua4 = 5, Qua8 = 6, Tet4 = 7, Pyr5 = 8, Pri6 = 9,
        Cub8 = 10, Te10 = 11, Cu20 = 12, Pr15 = 13, Py13 = 14, Tri7 = 15, Qua9 = 16, Te15 = 17, Py19 = 18,
        Pr21 = 19, Cu27 = 20, Rac2 = 21, Rac3 = 22, Lia3 = 23, Lia4 = 24, Lia6 = 25, Lia8 = 26,
    }
    Nature { Undetermined = 0, Diffuse = 1, Discrete = 2 }
    Points { Constant = 0, Nodes = 1, Centre = 2, Gauss = 3 }
    Behaviour { Isotropic = 0, Orthotropic = 1, PlasticIsotropic = 2, PlasticKinematic = 3, PlasticPerfect = 4, PhaseChange = 5, Damage = 6, Maxwell = 7, Kelvin = 8, ViscoplasticPerfect = 9, ViscoplasticChaboche = 10, Norton = 11 }
    StiffnessKind { Stiffness = 0, Conductivity = 1, Mass = 2, Capacity = 3, Damping = 4, Geometric = 5 }
    Sense { Equal = 0, AtMost = 1, AtLeast = 2 }
    SortFormat { Vtk = 0, Exce = 1, Avs = 2, Gibi = 3, Med = 4 }
    PlotDevice { Svg = 0, PostScript = 1, Png = 2 }
}

/// The names of a species follow its code in the file.
const DIFFUSION: usize = 13;

impl Code for Physics {
    fn code(self) -> usize {
        match self {
            Self::Bar => 0,
            Self::Beam => 1,
            Self::Timoshenko => 2,
            Self::Elastic => 3,
            Self::Conduction => 4,
            Self::Convection => 5,
            Self::Radiation => 6,
            Self::Coq2 => 7,
            Self::Dkt => 8,
            Self::Coq4 => 9,
            Self::Liquid => 10,
            Self::Interface => 11,
            Self::Porous => 12,
            Self::Diffusion(_) => DIFFUSION,
        }
    }

    fn from_code(code: usize) -> Option<Self> {
        Some(match code {
            0 => Self::Bar,
            1 => Self::Beam,
            2 => Self::Timoshenko,
            3 => Self::Elastic,
            4 => Self::Conduction,
            5 => Self::Convection,
            6 => Self::Radiation,
            7 => Self::Coq2,
            8 => Self::Dkt,
            9 => Self::Coq4,
            10 => Self::Liquid,
            11 => Self::Interface,
            12 => Self::Porous,
            DIFFUSION => Self::Diffusion(Species::DEFAULT),
            _ => return None,
        })
    }
}

/// Codes of the harmonics start here, away from the others: a damaged code must
/// not read as one.
const HARMONICS: usize = 1000;

impl Code for Space {
    fn code(self) -> usize {
        match self {
            Self::Line => 0,
            Self::PlaneStress => 1,
            Self::PlaneStrain => 2,
            Self::Solid => 3,
            Self::Axisymmetric => 4,
            // Its support point follows, where the mode may have one.
            Self::GeneralizedPlaneStrain(_) => 5,
            Self::Fourier(rank) => HARMONICS + usize::from(rank),
        }
    }

    fn from_code(code: usize) -> Option<Self> {
        Some(match code {
            0 => Self::Line,
            1 => Self::PlaneStress,
            2 => Self::PlaneStrain,
            3 => Self::Solid,
            4 => Self::Axisymmetric,
            5 => Self::GeneralizedPlaneStrain(None),
            _ => Self::Fourier(u16::try_from(code.checked_sub(HARMONICS)?).ok()?),
        })
    }
}

#[derive(Default)]
struct Writer {
    body: String,
    /// Session nodes in the order the file numbers them.
    nodes: Vec<NodeId>,
    numbers: HashMap<NodeId, usize>,
    /// Computations of the numbers, in the order the file numbers them.
    sources: HashMap<Source, usize>,
    tables: Vec<Rc<RefCell<Table>>>,
    depth: usize,
}

impl Writer {
    fn token(&mut self, t: impl std::fmt::Display) {
        let _ = write!(self.body, "{t} ");
    }

    /// Words are hexadecimal so that blanks and accents survive.
    fn word(&mut self, text: &str) {
        self.body.push('s');
        for b in text.bytes() {
            let _ = write!(self.body, "{b:02x}");
        }
        self.body.push(' ');
    }

    /// Name of an unknown of a matrix. That of a species brings its dual, which
    /// nothing else in the file may give.
    fn unknown(&mut self, name: &str) {
        match Species::of(name) {
            Some(s) => self.word(&format!("{}/{}", s.primal, s.dual)),
            None => self.word(name),
        }
    }

    fn real(&mut self, v: f64) {
        self.token(format_args!("{v:e}"));
    }

    /// A real with where it comes from.
    fn number(&mut self, v: &Real) {
        self.real(v.value());
        self.decimal(v.scale());
        match v.base() {
            None => self.token(EXACT),
            Some(Base { value, error, source }) => {
                self.token(COMPUTED);
                self.real(value);
                self.real(error);
                self.source(source);
            }
        }
    }

    /// 0 for data, then a number for each computation.
    fn source(&mut self, source: Source) {
        let next = self.sources.len() + 1;
        let number = if source == Source::DATA { 0 } else { *self.sources.entry(source).or_insert(next) };
        self.token(number);
    }

    fn decimal(&mut self, v: Decimal) {
        self.token(v.digits());
        self.token(v.exponent());
    }

    fn reals(&mut self, values: &[f64]) {
        self.token(values.len());
        values.iter().for_each(|&v| self.real(v));
    }

    fn node(&mut self, n: NodeId) {
        let next = self.nodes.len();
        let number = *self.numbers.entry(n).or_insert(next);
        if number == next {
            self.nodes.push(n);
        }
        self.token(number);
    }

    fn zone(&mut self, z: &Zone) {
        self.token(if z.loose { LOOSE_POINTS } else { z.kind.code() });
        self.word(&z.color);
        self.token(z.conn.len());
        z.conn.iter().for_each(|&n| self.node(n));
    }

    fn mesh(&mut self, m: &Mesh) {
        self.token(m.zones.len());
        m.zones.iter().for_each(|z| self.zone(z));
        self.token(m.sides.len());
        m.sides.iter().for_each(|s| self.mesh(s));
    }

    fn arrows(&mut self, arrows: &[Arrows]) {
        self.token(arrows.len());
        for a in arrows {
            self.node_field(&a.field);
            self.real(a.factor);
            self.token(a.comps.len());
            a.comps.iter().for_each(|c| self.word(c));
            self.word(&a.color);
        }
    }

    fn node_field(&mut self, f: &NodeField) {
        self.token(f.nature.code());
        self.word(&f.title);
        self.token(f.comps.len());
        for (name, values) in &f.comps {
            self.word(name);
            self.token(values.len());
            for (&n, &v) in values {
                self.node(n);
                self.real(v);
            }
        }
    }

    fn evolution(&mut self, e: &Evolution) {
        self.token(e.curves.len());
        e.curves.iter().for_each(|c| self.curve(c));
    }

    fn optional<T>(&mut self, value: Option<T>, write: impl FnOnce(&mut Self, T)) {
        self.token(u8::from(value.is_some()));
        if let Some(value) = value {
            write(self, value);
        }
    }

    fn options(&mut self, o: &Options) {
        // Taken apart so that a new option cannot be forgotten. `plots` counts
        // the figures of a run and is not a setting.
        let Options {
            dim,
            elem,
            space,
            echo,
            density,
            color,
            iterative,
            precision,
            ignored,
            sort_file,
            sort_format,
            save_file,
            restore_file,
            acqu_file,
            lect_file,
            plot_device,
            plot_file,
            plots: _,
        } = o;
        // These two came after the format: they join the named options, unless
        // they have their first value.
        let mut named = ignored.clone();
        if *iterative {
            named.push((ITERATIVE.0.into(), ITERATIVE.1.into()));
        }
        if *precision != Options::default().precision {
            named.push((PRECISION.into(), format!("{precision:e}")));
        }
        self.token(dim);
        self.optional(*elem, |w, e| w.token(e.code()));
        self.token(space.code());
        self.token(echo);
        self.real(*density);
        self.word(color);
        self.token(named.len());
        for (name, value) in &named {
            self.word(name);
            self.word(value);
        }
        self.optional(*sort_format, |w, f| w.token(f.code()));
        self.optional(*plot_device, |w, d| w.token(d.code()));
        for file in [sort_file, save_file, restore_file, acqu_file, lect_file, plot_file] {
            self.optional(file.as_deref(), Self::word);
        }
        self.pole(*space);
    }

    /// Written after everything else of a model zone or of the options, and only in
    /// that mode: the other files stay as they were.
    fn pole(&mut self, space: Space) {
        if let Space::GeneralizedPlaneStrain(pole) = space {
            self.optional(pole, Self::node);
        }
    }

    fn curve(&mut self, c: &Curve) {
        self.word(&c.x_name);
        self.word(&c.y_name);
        self.reals(&c.x);
        self.reals(&c.y);
    }

    fn value(&mut self, value: &Value) -> Result<()> {
        self.depth += 1;
        if self.depth > MAX_DEPTH {
            return Err(Error::value("objets trop imbriques pour SAUV"));
        }
        match value {
            Value::Null => self.token("N"),
            Value::Int(v) => {
                self.token("I");
                self.token(v);
            }
            Value::Real(v) => {
                self.token("RD");
                self.number(v);
            }
            Value::Word(w) => {
                self.token("W");
                self.word(w);
            }
            Value::Bool(v) => {
                self.token("B");
                self.token(u8::from(*v));
            }
            Value::Point(p) => {
                self.token("P");
                self.node(*p);
            }
            Value::Mesh(m) => {
                self.token("M");
                self.mesh(m);
            }
            Value::Reals(v) => {
                self.token("LR");
                self.reals(v);
            }
            Value::Ints(v) => {
                self.token("LI");
                self.token(v.len());
                v.iter().for_each(|x| self.token(x));
            }
            Value::Words(v) => {
                self.token("LM");
                self.token(v.len());
                v.iter().for_each(|x| self.word(x));
            }
            Value::NodeField(f) => {
                self.token("CP");
                self.node_field(f);
            }
            Value::NodeFields(list) => {
                self.token("LC");
                self.token(list.len());
                list.iter().for_each(|f| self.node_field(f));
            }
            Value::ElemField(f) => {
                let given = f.zones.iter().any(|z| !z.given.is_empty());
                self.token(if given { "CD" } else { "CE" });
                self.word(&f.subtype);
                self.token(f.zones.len());
                for z in &f.zones {
                    self.zone(&z.support);
                    self.token(z.points.code());
                    self.token(z.per_elem);
                    self.token(z.comps.len());
                    for (name, values) in &z.comps {
                        self.word(name);
                        self.reals(values);
                    }
                    self.token(z.curves.len());
                    for (name, curve) in &z.curves {
                        self.word(name);
                        self.curve(curve);
                    }
                    if given {
                        self.token(z.given.len());
                        for (name, value) in &z.given {
                            self.word(name);
                            self.number(value);
                        }
                    }
                }
            }
            Value::Model(m) => {
                // Taken apart, here and below, so that a new field cannot be forgotten.
                let Model { zones } = &**m;
                // `MB` adds the flag of `BBAR` to each zone. Older readers refuse it
                // rather than restore standard elements.
                let averages = zones.iter().any(|z| z.mean_dilatation);
                self.token(if averages { "MB" } else { "MO" });
                self.token(zones.len());
                for ModelZone { support, physics, space, behaviour, mean_dilatation } in zones {
                    self.zone(support);
                    self.token(physics.code());
                    self.token(space.code());
                    self.token(behaviour.code());
                    if let Some(species) = physics.species() {
                        self.word(species.primal);
                        self.word(species.dual);
                    }
                    self.pole(*space);
                    if averages {
                        self.token(u8::from(*mean_dilatation));
                    }
                }
            }
            Value::Stiffness(k) => {
                self.token("K");
                let Stiffness { blocks, kind } = &**k;
                self.token(kind.code());
                self.token(blocks.len());
                for block in blocks {
                    match &**block {
                        StiffBlock::Elements(ElementBlock {
                            support,
                            pole,
                            dofs,
                            unit,
                            scale,
                            error,
                            source,
                        }) => {
                            // `EP` adds the node that every element holds.
                            self.token(if pole.is_some() { "EP" } else { "ES" });
                            self.zone(support);
                            pole.iter().for_each(|&n| self.node(n));
                            self.token(dofs.len());
                            for &(local, name) in dofs {
                                self.token(local);
                                self.unknown(name);
                            }
                            self.reals(unit);
                            self.number(scale);
                            self.real(*error);
                            self.source(*source);
                        }
                        StiffBlock::Constraints(list) => {
                            self.token("C");
                            self.token(list.len());
                            for Constraint { sense, multiplier, terms } in list {
                                self.token(sense.code());
                                self.node(*multiplier);
                                self.token(terms.len());
                                for &(n, name, v) in terms {
                                    self.node(n);
                                    self.unknown(name);
                                    self.real(v);
                                }
                            }
                        }
                    }
                }
            }
            Value::Table(t) => {
                if let Some(i) = self.tables.iter().position(|x| Rc::ptr_eq(x, t)) {
                    self.token("TR");
                    self.token(i);
                } else {
                    self.tables.push(t.clone());
                    self.token("T");
                    let entries: Vec<_> = t
                        .borrow()
                        .iter()
                        .filter(|(_, v)| !matches!(v, Value::Procedure(_)))
                        .map(|(k, v)| (k.clone(), v.clone()))
                        .collect();
                    self.token(entries.len());
                    for (key, value) in entries {
                        self.value(&match key {
                            Key::Point(p) => Value::Point(p),
                            other => other.value(),
                        })?;
                        self.value(&value)?;
                    }
                }
            }
            Value::Evolution(e) => {
                // `EC` came with the colours: other curves are written as before.
                let colored = e.curves.iter().any(|c| !c.color.is_empty());
                self.token(if colored { "EC" } else { "EV" });
                self.evolution(e);
                if colored {
                    e.curves.iter().for_each(|c| self.word(&c.color));
                }
            }
            Value::Loading(loads) => {
                // Older readers know loadings without followers only (`CF` adds
                // them), then without `LIBRE` (`CL` adds it).
                let libre = loads.iter().any(|l| l.libre);
                let followers = libre || loads.iter().any(|l| l.follows.is_some());
                self.token(if libre {
                    "CL"
                } else if followers {
                    "CF"
                } else {
                    "CH"
                });
                self.token(loads.len());
                for Load { name, field, evolution, follows, libre: fixed } in loads.iter() {
                    self.word(name);
                    self.node_field(field);
                    self.evolution(evolution);
                    if libre {
                        self.token(u8::from(*fixed));
                    }
                    if followers {
                        self.token(u8::from(follows.is_some()));
                        follows.iter().for_each(|m| self.mesh(m));
                    }
                }
            }
            Value::Deformed(shapes) => {
                // `DV` adds the arrows of each shape; a `DEFORME` without any is
                // written as before.
                let arrows = shapes.iter().any(|s| !s.arrows.is_empty());
                self.token(if arrows { "DV" } else { "DF" });
                self.token(shapes.len());
                for s in shapes.iter() {
                    self.mesh(&s.mesh);
                    self.token(u8::from(s.field.is_some()));
                    if let Some(f) = &s.field {
                        self.node_field(f);
                    }
                    self.real(s.factor);
                    self.word(&s.color);
                    if arrows {
                        self.arrows(&s.arrows);
                    }
                }
            }
            Value::Vectors(arrows) => {
                self.token("VE");
                self.arrows(arrows);
            }
            Value::Cloud(columns) => {
                self.token("NU");
                self.token(columns.len());
                for (name, value) in columns.iter() {
                    self.word(name);
                    self.value(value)?;
                }
            }
            Value::Configur(o) => {
                self.token("CG");
                self.options(o);
            }
            Value::Positions(places) => {
                self.token("GF");
                self.token(places.len());
                for &(n, xyz) in places.iter() {
                    self.node(n);
                    xyz.into_iter().for_each(|x| self.real(x));
                }
            }
            Value::Procedure(p) => {
                return Err(Error::unsupported(format!("SAUV d'une procedure ({})", p.name)));
            }
        }
        self.depth -= 1;
        Ok(())
    }
}

/// `SAUV [names...]`: without names, every variable but the procedures.
pub fn save(it: &mut Interp, operands: &[Expr]) -> Result<()> {
    let path = it.options.save_file.clone().ok_or_else(|| Error::operand("donner OPTI SAUV 'fichier'"))?;
    let mut names = named(operands)?;
    let explicit = !names.is_empty();
    if !explicit {
        names = it.visible_names().into_iter().collect();
    }
    let mut w = Writer::default();
    let mut count = 0;
    for name in &names {
        let value = it.lookup(name).ok_or_else(|| Error::value(format!("{name} n'existe pas")))?;
        if !explicit && matches!(value, Value::Procedure(_) | Value::Null) {
            continue;
        }
        let value = value.canonical(&it.nodes)?;
        w.word(name);
        w.value(&value)?;
        count += 1;
    }
    let mut out = format!("{HEADER}\n{} ", w.nodes.len());
    for &n in &w.nodes {
        let [x, y, z] = it.nodes.xyz(n);
        let _ = write!(out, "{x:e} {y:e} {z:e} {:e} ", it.nodes.density(n));
    }
    let _ = write!(out, "\n{count}\n{}\n", w.body);
    std::fs::write(&path, out).map_err(|e| file_error(&path, e))
}

fn corrupt() -> Error {
    Error::new(ErrorKind::Value, "fichier de sauvegarde illisible ou tronque")
}

struct Reader<'a> {
    tokens: std::str::SplitAsciiWhitespace<'a>,
    nodes: Vec<NodeId>,
    /// Computations of the numbers of this file. Nothing tells whether those of
    /// the session or of another file are the same.
    sources: HashMap<usize, Source>,
    tables: Vec<Rc<RefCell<Table>>>,
    depth: usize,
    /// Written under [`FIRST_HEADER`].
    first_version: bool,
}

impl<'a> Reader<'a> {
    fn new(text: &'a str) -> Self {
        Self {
            tokens: text.split_ascii_whitespace(),
            nodes: Vec::new(),
            sources: HashMap::new(),
            tables: Vec::new(),
            depth: 0,
            first_version: false,
        }
    }

    fn token(&mut self) -> Result<&str> {
        self.tokens.next().ok_or_else(corrupt)
    }

    fn parse<T: std::str::FromStr>(&mut self) -> Result<T> {
        self.token()?.parse().map_err(|_| corrupt())
    }

    /// A count of items still to read: never more than the file can hold.
    fn count(&mut self) -> Result<usize> {
        let n: usize = self.parse()?;
        if n > self.tokens.clone().count() {
            return Err(corrupt());
        }
        Ok(n)
    }

    fn many<T>(&mut self, mut read: impl FnMut(&mut Self) -> Result<T>) -> Result<Vec<T>> {
        let n = self.count()?;
        (0..n).map(|_| read(self)).collect()
    }

    fn word(&mut self) -> Result<String> {
        let hex = self.token()?.strip_prefix('s').ok_or_else(corrupt)?;
        if !hex.len().is_multiple_of(2) || !hex.bytes().all(|b| b.is_ascii_hexdigit()) {
            return Err(corrupt());
        }
        let bytes = (0..hex.len())
            .step_by(2)
            .map(|i| u8::from_str_radix(&hex[i..i + 2], 16).map_err(|_| corrupt()))
            .collect::<Result<Vec<u8>>>()?;
        String::from_utf8(bytes).map_err(|_| corrupt())
    }

    fn number(&mut self) -> Result<Real> {
        let (value, scale) = (self.parse()?, self.decimal()?);
        let base = match self.parse()? {
            EXACT => None,
            // Written without its error nor its computation.
            FORMER => Real::from(self.parse::<f64>()?).base(),
            COMPUTED => Some(Base { value: self.parse()?, error: self.error()?, source: self.source()? }),
            _ => return Err(corrupt()),
        };
        Ok(Real::from_parts(value, scale, base))
    }

    fn error(&mut self) -> Result<f64> {
        self.parse().and_then(|e: f64| if e >= 0.0 { Ok(e) } else { Err(corrupt()) })
    }

    fn source(&mut self) -> Result<Source> {
        Ok(match self.parse()? {
            0 => Source::DATA,
            number => *self.sources.entry(number).or_insert_with(Source::unknown),
        })
    }

    fn decimal(&mut self) -> Result<Decimal> {
        Decimal::new(self.parse()?, self.parse()?).ok_or_else(corrupt)
    }

    fn pick<T: Code>(&mut self) -> Result<T> {
        T::from_code(self.parse()?).ok_or_else(corrupt)
    }

    fn node(&mut self) -> Result<NodeId> {
        let i: usize = self.parse()?;
        self.nodes.get(i).copied().ok_or_else(corrupt)
    }

    fn zone(&mut self) -> Result<Zone> {
        let code: usize = self.parse()?;
        let loose = code == LOOSE_POINTS;
        let kind = if loose { ElemKind::Poi1 } else { ElemKind::from_code(code).ok_or_else(corrupt)? };
        let color = self.word()?;
        let conn = self.many(Self::node)?;
        if !conn.len().is_multiple_of(kind.nodes()) {
            return Err(corrupt());
        }
        Ok(Zone { loose, ..Zone::new(kind, &color, conn) })
    }

    fn mesh(&mut self) -> Result<Mesh> {
        self.depth += 1;
        if self.depth > MAX_DEPTH {
            return Err(corrupt());
        }
        let zones = self.many(Self::zone)?;
        let sides = self.many(|r| r.mesh().map(Rc::new))?;
        self.depth -= 1;
        // A side is part of its mesh: operators that move a mesh rely on it.
        if !sides.is_empty() {
            let own: HashSet<NodeId> = zones.iter().flat_map(|z| z.conn.iter().copied()).collect();
            let mut nodes = sides.iter().flat_map(|s| s.zones.iter()).flat_map(|z| z.conn.iter());
            if !nodes.all(|n| own.contains(n)) {
                return Err(corrupt());
            }
        }
        Ok(Mesh { zones, sides })
    }

    fn arrows(&mut self) -> Result<Vec<Arrows>> {
        self.many(|r| {
            let field = Rc::new(r.node_field()?);
            let factor = r.parse()?;
            Ok(Arrows { field, factor, comps: r.many(Self::word)?, color: r.word()? })
        })
    }

    fn node_field(&mut self) -> Result<NodeField> {
        let mut out = NodeField::new(self.pick()?);
        out.title = self.word()?;
        out.comps = self.many(|r| {
            let name = r.word()?;
            let values = r.many(|r| Ok((r.node()?, r.parse::<f64>()?)))?;
            Ok((name, values.into_iter().collect::<BTreeMap<_, _>>()))
        })?;
        Ok(out)
    }

    fn evolution(&mut self) -> Result<Evolution> {
        Ok(Evolution { curves: self.many(Self::curve)? })
    }

    fn optional<T>(&mut self, read: impl FnOnce(&mut Self) -> Result<T>) -> Result<Option<T>> {
        match self.parse::<u8>()? {
            0 => Ok(None),
            1 => read(self).map(Some),
            _ => Err(corrupt()),
        }
    }

    fn options(&mut self) -> Result<Options> {
        let dim: usize = self.parse()?;
        if dim > 3 {
            return Err(corrupt());
        }
        let elem = self.optional(Self::pick)?;
        let space = self.pick()?;
        let echo = self.parse()?;
        let density = self.parse()?;
        let color = self.word()?;
        let mut ignored = self.many(|r| Ok((r.word()?, r.word()?)))?;
        let mut iterative = false;
        let mut precision = Options::default().precision;
        let mut unread = false;
        ignored.retain(|(name, value)| match name.as_str() {
            name if name == ITERATIVE.0 => {
                iterative = value == ITERATIVE.1;
                unread |= !iterative;
                false
            }
            PRECISION => {
                precision = value.parse().unwrap_or(f64::NAN);
                false
            }
            _ => true,
        });
        if unread {
            return Err(corrupt());
        }
        let mut options = Options {
            dim,
            elem,
            space,
            echo,
            density,
            color,
            iterative,
            precision,
            ignored,
            sort_format: self.optional(Self::pick)?,
            plot_device: self.optional(Self::pick)?,
            sort_file: self.optional(Self::word)?,
            save_file: self.optional(Self::word)?,
            restore_file: self.optional(Self::word)?,
            acqu_file: self.optional(Self::word)?,
            lect_file: self.optional(Self::word)?,
            plot_file: self.optional(Self::word)?,
            plots: 0,
        };
        options.space = self.with_pole(options.space)?;
        // Only what `OPTI` can set is read back.
        if !text::settable(&options) {
            return Err(corrupt());
        }
        Ok(options)
    }

    fn with_pole(&mut self, space: Space) -> Result<Space> {
        match space {
            Space::GeneralizedPlaneStrain(_) => self.optional(Self::node).map(Space::GeneralizedPlaneStrain),
            other => Ok(other),
        }
    }

    fn curve(&mut self) -> Result<Curve> {
        let (x_name, y_name) = (self.word()?, self.word()?);
        let (x, y) = (self.many(Self::parse)?, self.many(Self::parse)?);
        if x.len() != y.len() {
            return Err(corrupt());
        }
        Ok(Curve { x_name, y_name, x, y, ..Curve::default() })
    }

    /// Reads what the first version of the format did not hold.
    fn since_second<T: Default>(&mut self, read: impl FnOnce(&mut Self) -> Result<T>) -> Result<T> {
        if self.first_version { Ok(T::default()) } else { read(self) }
    }

    /// An unknown name as the static string the matrices expect.
    fn unknown(&mut self) -> Result<&'static str> {
        let name = self.word()?;
        if let Some((primal, dual)) = name.split_once('/') {
            return Ok(Species::declare(primal, dual)?.primal);
        }
        matrix::primal_name(&name).ok_or_else(corrupt)
    }

    fn value(&mut self) -> Result<Value> {
        self.depth += 1;
        if self.depth > MAX_DEPTH {
            return Err(corrupt());
        }
        let tag = self.token()?.to_owned();
        let value = match tag.as_str() {
            "N" => Value::Null,
            "I" => Value::Int(self.parse()?),
            "R" => Value::real(self.parse()?),
            // Tags with a D came with the exact decimals, and S with the computations.
            "RD" => Value::Real(self.number()?),
            "W" => Value::word(&self.word()?),
            "B" => Value::Bool(self.parse::<u8>()? != 0),
            "P" => Value::Point(self.node()?),
            "M" => Value::Mesh(Rc::new(self.mesh()?)),
            "LR" => Value::Reals(Rc::new(self.many(Self::parse)?)),
            "LI" => Value::Ints(Rc::new(self.many(Self::parse)?)),
            "LM" => Value::Words(Rc::new(self.many(Self::word)?)),
            "CP" => Value::NodeField(Rc::new(self.node_field()?)),
            "LC" => Value::NodeFields(Rc::new(self.many(Self::node_field)?)),
            "CE" | "CD" => {
                let subtype = self.word()?;
                let zones = self.many(|r| {
                    let support = Rc::new(r.zone()?);
                    let points = r.pick()?;
                    let per_elem: usize = r.parse()?;
                    let mut zone = FieldZone::new(support, points, per_elem);
                    zone.comps = r.many(|r| Ok((r.word()?, r.many(Self::parse)?)))?;
                    zone.curves = r.since_second(|r| r.many(|r| Ok((r.word()?, Rc::new(r.curve()?)))))?;
                    if tag == "CD" {
                        zone.given = r.many(|r| Ok((r.word()?, r.number()?)))?;
                    }
                    let expected = per_elem.checked_mul(zone.support.len()).ok_or_else(corrupt)?;
                    if per_elem == 0 || zone.comps.iter().any(|c| c.1.len() != expected) {
                        return Err(corrupt());
                    }
                    Ok(zone)
                })?;
                Value::ElemField(Rc::new(ElemField { zones, subtype }))
            }
            "MO" | "MB" => {
                let zones = self.many(|r| {
                    let support = Rc::new(r.zone()?);
                    let (mut physics, space) = (r.pick()?, r.pick::<Space>()?);
                    let behaviour = r.since_second(Self::pick)?;
                    if matches!(physics, Physics::Diffusion(_)) {
                        physics = Physics::Diffusion(Species::declare(&r.word()?, &r.word()?)?);
                    }
                    let space = r.with_pole(space)?;
                    // Only a mechanical section moves as a whole, and it always has its point.
                    let whole = physics == Physics::Elastic && space.is_generalized();
                    if whole != space.pole().is_some() {
                        return Err(corrupt());
                    }
                    let mean_dilatation = match if tag == "MB" { r.token()? } else { "0" } {
                        "0" => false,
                        "1" if physics == Physics::Elastic => true,
                        _ => return Err(corrupt()),
                    };
                    Ok(ModelZone { support, physics, space, behaviour, mean_dilatation })
                })?;
                Value::Model(Rc::new(Model { zones }))
            }
            "K" => {
                let kind = self.pick()?;
                let blocks = self.many(|r| {
                    let block = match r.token()? {
                        tag @ ("E" | "ED" | "ES" | "EP") => {
                            let tag = tag.to_owned();
                            let support = Rc::new(r.zone()?);
                            let pole = if tag == "EP" { Some(r.node()?) } else { None };
                            let dofs = r.many(|r| Ok((r.parse::<usize>()?, r.unknown()?)))?;
                            let data: Vec<f64> = r.many(Self::parse)?;
                            let mut block =
                                ElementBlock { pole, ..ElementBlock::computed(support, dofs, data) };
                            if tag == "ED" {
                                let scale = r.decimal()?;
                                block.scale = Real::from_parts(scale.value(), scale, None);
                                if r.parse::<u8>()? != 0 {
                                    (block.error, block.source) = (0.0, Source::DATA);
                                }
                            } else if tag != "E" {
                                block.scale = r.number()?;
                                (block.error, block.source) = (r.error()?, r.source()?);
                            }
                            block.check().map_err(|_| corrupt())?;
                            StiffBlock::Elements(block)
                        }
                        "C" => StiffBlock::Constraints(r.many(|r| {
                            let sense = r.since_second(Self::pick)?;
                            let multiplier = r.node()?;
                            let terms = r.many(|r| Ok((r.node()?, r.unknown()?, r.parse()?)))?;
                            if terms.is_empty() {
                                return Err(corrupt());
                            }
                            Ok(Constraint { sense, multiplier, terms })
                        })?),
                        _ => return Err(corrupt()),
                    };
                    Ok(Rc::new(block))
                })?;
                Value::Stiffness(Rc::new(Stiffness { blocks, kind }))
            }
            "TR" => {
                let i: usize = self.parse()?;
                Value::Table(self.tables.get(i).cloned().ok_or_else(corrupt)?)
            }
            "T" => {
                let table = Rc::new(RefCell::new(Table::new()));
                self.tables.push(table.clone());
                for _ in 0..self.count()? {
                    let key = Key::try_from(&self.value()?)?;
                    let value = self.value()?;
                    table.borrow_mut().insert(key, value);
                }
                Value::Table(table)
            }
            tag @ ("EV" | "EC") => {
                let colored = tag == "EC";
                let mut evolution = self.evolution()?;
                for curve in evolution.curves.iter_mut().filter(|_| colored) {
                    curve.color = self.word()?;
                    if !curve.color.is_empty() && !is_color(&curve.color) {
                        return Err(corrupt());
                    }
                }
                Value::Evolution(Rc::new(evolution))
            }
            // `CONFIGUR` was saved under `CF` before it got `CG`. Loads go on with
            // their count and a name, a `CONFIGUR` with its dimension and a flag.
            "CF" if self.tokens.clone().nth(1).is_some_and(|t| !t.starts_with('s')) => {
                Value::Configur(Rc::new(self.options()?))
            }
            tag @ ("CH" | "CF" | "CL") => {
                let flagged = tag == "CL";
                let followers = flagged || tag == "CF";
                Value::Loading(Rc::new(self.many(|r| {
                    let name = r.word()?;
                    let field = Rc::new(r.node_field()?);
                    let evolution = Rc::new(r.evolution()?);
                    if evolution.curves.is_empty() {
                        return Err(corrupt());
                    }
                    let libre = flagged && r.parse::<u8>()? != 0;
                    let follows = match followers && r.parse::<u8>()? != 0 {
                        true => Some(Rc::new(r.mesh()?)),
                        false => None,
                    };
                    Ok(Load { name, field, evolution, follows, libre })
                })?))
            }
            tag @ ("DF" | "DV") => {
                let arrows = tag == "DV";
                Value::Deformed(Rc::new(self.many(|r| {
                    let mesh = Rc::new(r.mesh()?);
                    let field = match r.parse::<u8>()? {
                        0 => None,
                        _ => Some(Rc::new(r.node_field()?)),
                    };
                    let (factor, color) = (r.parse()?, r.word()?);
                    let arrows = if arrows { r.arrows()? } else { Vec::new() };
                    Ok(Shape { mesh, field, factor, color, arrows })
                })?))
            }
            "VE" => Value::Vectors(Rc::new(self.arrows()?)),
            "CG" => Value::Configur(Rc::new(self.options()?)),
            "GF" => Value::Positions(Rc::new(self.many(|r| {
                let place = (r.node()?, [r.parse::<f64>()?, r.parse()?, r.parse()?]);
                if place.1.iter().all(|x| x.is_finite()) { Ok(place) } else { Err(corrupt()) }
            })?)),
            "NU" => Value::Cloud(Rc::new(self.many(|r| Ok((r.word()?, r.value()?)))?)),
            _ => return Err(corrupt()),
        };
        self.depth -= 1;
        Ok(value)
    }
}

/// `REST`: defines every object of the file named by `OPTI REST`.
pub fn restore(it: &mut Interp, operands: &[Expr]) -> Result<()> {
    if !named(operands)?.is_empty() {
        return Err(Error::operand("REST ne prend pas d'operande"));
    }
    let path = it.options.restore_file.clone().ok_or_else(|| Error::operand("donner OPTI REST 'fichier'"))?;
    let text = std::fs::read_to_string(&path).map_err(|e| file_error(&path, e))?;
    let mut r = Reader::new(&text);
    r.first_version = match r.tokens.next() {
        Some(HEADER) => false,
        Some(FIRST_HEADER) => true,
        _ => return Err(corrupt()),
    };
    let count = r.count()?;
    it.nodes.reserve(count)?;
    for _ in 0..count {
        let xyz = [r.parse()?, r.parse()?, r.parse()?];
        let density = r.parse()?;
        r.nodes.push(it.nodes.add(xyz, density)?);
    }
    // The whole file is read before any name changes.
    let objects = r.many(|r| Ok((r.word()?, r.value()?)))?;
    for (name, value) in objects {
        it.set(&name, value);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What is read is written again in the same way. Computations get new
    /// sources, so that comparing the values themselves says nothing.
    fn round_trip(value: &Value) -> Value {
        let mut w = Writer::default();
        w.value(value).unwrap();
        let nodes = w.nodes.clone();
        let mut r = Reader { nodes, ..Reader::new(&w.body) };
        let out = r.value().unwrap();
        assert!(r.tokens.next().is_none());
        let mut again = Writer::default();
        again.value(&out).unwrap();
        assert_eq!((again.body, again.nodes), (w.body, w.nodes));
        out
    }

    /// Every variant, listed by its codes: the first unused one ends the list.
    fn all<T: Code>() -> impl Iterator<Item = T> {
        (0..).map_while(T::from_code)
    }

    /// Files already written hold these numbers.
    #[test]
    fn behaviours_keep_their_codes() {
        use Behaviour::*;
        let known = [
            Isotropic,
            Orthotropic,
            PlasticIsotropic,
            PlasticKinematic,
            PlasticPerfect,
            PhaseChange,
            Damage,
            Maxwell,
            Kelvin,
            ViscoplasticPerfect,
            ViscoplasticChaboche,
            Norton,
        ];
        assert!(all::<Behaviour>().eq(known));
    }

    #[test]
    fn every_model_and_matrix_survives() {
        let mut models = 0;
        for shape in all::<ElemKind>() {
            let support = Rc::new(Zone::new(shape, "ROUG", (0..2 * shape.nodes()).collect()));
            for physics in all::<Physics>() {
                let harmonics = [0, 1, u16::MAX].map(Space::Fourier);
                for space in all::<Space>().chain(harmonics) {
                    // Generalized plane strain goes with its support point.
                    let space = match space {
                        Space::GeneralizedPlaneStrain(_) if physics == Physics::Elastic => {
                            Space::GeneralizedPlaneStrain(Some(7))
                        }
                        other => other,
                    };
                    for behaviour in all::<Behaviour>() {
                        for mean_dilatation in [false, true] {
                            if mean_dilatation && physics != Physics::Elastic {
                                continue;
                            }
                            let support = support.clone();
                            let zone = ModelZone { support, physics, space, behaviour, mean_dilatation };
                            let model = Model { zones: vec![zone] };
                            let Value::Model(back) = round_trip(&Value::Model(Rc::new(model.clone()))) else {
                                panic!("not a model");
                            };
                            assert_eq!(*back, model);
                            models += 1;
                        }
                    }
                }
            }
            for kind in all::<StiffnessKind>() {
                let dofs = vec![(0, "UR"), (shape.nodes() - 1, "RT")];
                let data = vec![0.1, -1e-300, 1e300, 1.0 / 3.0, 5.0, 6.0, 7.0, 8.0];
                let terms = vec![(0, "UZ", 1.0), (1, "T", 1e-15)];
                let computed = ElementBlock::computed(support.clone(), dofs, data);
                let data = ElementBlock { error: 0.0, source: Source::DATA, ..computed.clone() };
                let scaled = data.scaled(Real::literal("-3.E30").unwrap());
                let twice = computed.scaled(0.1.into());
                let held = ElementBlock { pole: Some(7), ..data.clone() };
                let blocks = vec![
                    Rc::new(StiffBlock::Elements(computed)),
                    Rc::new(StiffBlock::Elements(scaled)),
                    Rc::new(StiffBlock::Elements(twice)),
                    Rc::new(StiffBlock::Elements(held)),
                    Rc::new(StiffBlock::Constraints(
                        all::<Sense>()
                            .map(|sense| Constraint { sense, multiplier: 2, terms: terms.clone() })
                            .collect(),
                    )),
                ];
                let matrix = Stiffness { blocks, kind };
                let Value::Stiffness(back) = round_trip(&Value::Stiffness(Rc::new(matrix.clone()))) else {
                    panic!("not a matrix");
                };
                let elements = |k: &Stiffness| k.elements().cloned().collect::<Vec<_>>();
                let (back, matrix) = (elements(&back), elements(&matrix));
                assert_eq!((&back[1], &back[3]), (&matrix[1], &matrix[3]));
                // Copies of one computation stay so.
                assert_eq!((back[0].source, &back[0].unit), (back[2].source, &matrix[0].unit));
                assert_eq!(back[2].data(), matrix[2].data());
            }
        }
        assert_eq!(models, 27 * (14 + 1) * 9 * 12);
    }

    /// Models without `BBAR` are written as before, and files that lack the flag are
    /// read. A flag that no element can have is refused.
    #[test]
    fn mean_dilatation_has_its_own_tag() {
        let support = Rc::new(Zone::new(ElemKind::Qua4, "ROUG", vec![0, 1, 2, 3]));
        let plain = ModelZone::new(support, Physics::Elastic, Space::PlaneStrain);
        let averaged = ModelZone { mean_dilatation: true, ..plain.clone() };
        let written = |zones: Vec<ModelZone>| {
            let model = Model { zones };
            let Value::Model(back) = round_trip(&Value::Model(Rc::new(model.clone()))) else {
                panic!("not a model");
            };
            assert_eq!(*back, model);
            let mut w = Writer::default();
            w.value(&Value::Model(Rc::new(model))).unwrap();
            w.body.trim().to_owned()
        };
        let former = written(vec![plain.clone()]);
        assert!(former.starts_with("MO 1 "), "{former}");
        let both = written(vec![averaged, plain]);
        assert!(both.starts_with("MB 2 ") && both.ends_with(" 0"), "{both}");
        let read = |body: &str| Reader { nodes: vec![0, 1, 2, 3], ..Reader::new(body) }.value();
        assert!(read(&former).is_ok());
        let flagged = format!("MB{} 1", &former[2..]);
        assert!(read(&flagged).is_ok());
        for bad in [former.replacen("MO", "MB", 1), format!("MB{} 2", &former[2..])] {
            assert!(read(&bad).is_err(), "{bad}");
        }
    }

    /// Neither the names of a species nor their pairing are lost, and the codes
    /// that older files hold keep their meaning.
    #[test]
    fn species_survive() {
        let species = Species::declare("C1", "J1").unwrap();
        let support = Rc::new(Zone::new(ElemKind::Seg2, "ROUG", vec![0, 1]));
        let model = Model { zones: vec![ModelZone::new(support, Physics::Diffusion(species), Space::Line)] };
        let Value::Model(back) = round_trip(&Value::Model(Rc::new(model.clone()))) else {
            panic!("not a model");
        };
        assert_eq!(*back, model);
        let terms = vec![(0, "C1", 1.0), (1, "CO", 2.0)];
        let list = vec![Constraint { sense: Sense::Equal, multiplier: 2, terms }];
        let matrix = Stiffness::single(StiffBlock::Constraints(list), StiffnessKind::Stiffness);
        let mut w = Writer::default();
        w.value(&Value::Stiffness(Rc::new(matrix.clone()))).unwrap();
        // Another run knows nothing of them.
        let (body, nodes) = (w.body, w.nodes);
        let (terms, dual) = std::thread::spawn(move || {
            let mut r = Reader { nodes, ..Reader::new(&body) };
            let Value::Stiffness(k) = r.value().unwrap() else { panic!("not a matrix") };
            (k.constraints().next().unwrap().terms.clone(), matrix::dual_of("C1"))
        })
        .join()
        .unwrap();
        assert_eq!((&terms, dual), (&matrix.constraints().next().unwrap().terms, Some("J1")));
        let codes = [(0, Physics::Bar), (4, Physics::Conduction), (12, Physics::Porous)];
        assert!(codes.iter().all(|(code, physics)| Physics::from_code(*code) == Some(*physics)));
    }

    #[test]
    fn material_curves_survive() {
        let support = Rc::new(Zone::new(ElemKind::Seg2, "ROUG", vec![0, 1]));
        let mut zone = FieldZone::new(support, Points::Constant, 1);
        zone.comps = vec![("YOUN".into(), vec![2e11])];
        zone.given =
            vec![("YOUN".into(), Real::literal("2.E11").unwrap()), ("NU".into(), (1.0 / 3.0).into())];
        let curve = Curve {
            x_name: "EPSI".into(),
            y_name: "SIGM".into(),
            x: vec![0.0, 1e-3],
            y: vec![0.0, 2e8],
            ..Curve::default()
        };
        zone.curves = vec![("TRAC".into(), Rc::new(curve))];
        let field = ElemField { zones: vec![zone], subtype: "CARACTERISTIQUES".into() };
        let Value::ElemField(back) = round_trip(&Value::ElemField(Rc::new(field.clone()))) else {
            panic!("not a field");
        };
        assert_eq!(
            (&back.zones[0].comps, &back.zones[0].curves),
            (&field.zones[0].comps, &field.zones[0].curves)
        );
        assert_eq!(back.zones[0].given[0], field.zones[0].given[0]);
    }

    #[test]
    fn curve_colours_survive_and_the_former_tag_is_unchanged() {
        let curve = |color: &str| Curve {
            x_name: "T".into(),
            y_name: "F".into(),
            x: vec![0.0],
            y: vec![1.0],
            color: color.into(),
        };
        let written = |curves: Vec<Curve>| {
            let value = Value::Evolution(Rc::new(Evolution { curves: curves.clone() }));
            let Value::Evolution(back) = round_trip(&value) else { panic!("not curves") };
            assert_eq!(back.curves, curves);
            let mut writer = Writer::default();
            writer.value(&value).unwrap();
            writer.body.trim().to_owned()
        };
        assert!(written(vec![curve("ROUG"), curve("")]).starts_with("EC"));
        let plain = written(vec![curve("")]);
        assert_eq!(plain, "EV 1 s54 s46 1 0e0 1 1e0");
        for bad in ["EC 1 s54 s46 1 0e0 1 1e0", "EC 1 s54 s46 1 0e0 1 1e0 s42"] {
            assert!(Reader::new(bad).value().is_err());
        }
    }

    #[test]
    fn follower_loads_survive() {
        let curve = Curve {
            x_name: "T".into(),
            y_name: "F".into(),
            x: vec![0.0, 1.0],
            y: vec![0.0, 1.0],
            ..Curve::default()
        };
        let load = |name: &str, follows| Load {
            name: name.into(),
            field: Rc::new(NodeField::scalar("P", [(0, 2.0), (1, 2.0)].into(), Nature::Diffuse)),
            evolution: Rc::new(Evolution { curves: vec![curve.clone()] }),
            follows,
            libre: false,
        };
        let edge = Mesh::single(Zone::new(ElemKind::Seg2, "ROUG", vec![0, 1]));
        let loads = vec![load("MECA", None), load("PSUI", Some(Rc::new(edge.clone())))];
        let Value::Loading(back) = round_trip(&Value::Loading(Rc::new(loads))) else { panic!("not loads") };
        assert!(back[0].follows.is_none());
        assert_eq!(back[1].follows.as_deref(), Some(&edge));
    }

    #[test]
    fn libre_loads_survive_and_the_former_tags_are_unchanged() {
        let curve =
            Curve { x_name: "T".into(), y_name: "F".into(), x: vec![0.0], y: vec![1.0], ..Curve::default() };
        let load = |libre| Load {
            name: "MECA".into(),
            field: Rc::new(NodeField::scalar("FX", [(0, 2.0)].into(), Nature::Discrete)),
            evolution: Rc::new(Evolution { curves: vec![curve.clone()] }),
            follows: None,
            libre,
        };
        let loads = Value::Loading(Rc::new(vec![load(false), load(true)]));
        let Value::Loading(back) = round_trip(&loads) else { panic!("not loads") };
        assert_eq!(back.iter().map(|l| l.libre).collect::<Vec<_>>(), [false, true]);
        let tag = |value: &Value| {
            let mut writer = Writer::default();
            writer.value(value).unwrap();
            writer.body.split_whitespace().next().unwrap().to_owned()
        };
        assert_eq!(tag(&loads), "CL");
        assert_eq!(tag(&Value::Loading(Rc::new(vec![load(false)]))), "CH");
    }

    /// Files of the first version stay readable.
    #[test]
    fn first_version_is_read() {
        let body = "MO 1 1 s 2 0 1 0 1 K 0 1 C 1 1 1 0 s5558 1e0";
        let mut r = Reader { nodes: vec![0, 1], first_version: true, ..Reader::new(body) };
        let Value::Model(model) = r.value().unwrap() else { panic!("not a model") };
        assert_eq!(model.zones[0].behaviour, Behaviour::Isotropic);
        let Value::Stiffness(k) = r.value().unwrap() else { panic!("not a matrix") };
        assert!(!k.is_unilateral());
        assert_eq!(k.constraints().next().unwrap().terms, [(0, "UX", 1.0)]);
    }

    /// Numbers written before their computations were.
    #[test]
    fn former_numbers_are_read() {
        let body = "RD 2e0 2 0 0 RD 2e0 1 0 1 2e0 R 2e0 K 0 2 ED 0 s 1 0 1 0 s5558 1 1e0 4 0 1 E 0 s 1 0 1 0 s5558 1 4e0";
        let mut r = Reader { nodes: vec![0], ..Reader::new(body) };
        let mut real = || match r.value().unwrap() {
            Value::Real(v) => v,
            _ => panic!("not a real"),
        };
        let (exact, computed, older) = (real(), real(), real());
        assert_eq!(exact, Real::literal("2.").unwrap());
        assert_eq!([computed, older].map(|v| v.estimate().0), [2.0, 2.0]);
        assert!(computed.estimate().1 > 0.0 && computed.identity() != older.identity());
        let Value::Stiffness(k) = r.value().unwrap() else { panic!("not a matrix") };
        let blocks: Vec<&ElementBlock> = k.elements().collect();
        assert_eq!((&*blocks[0].data(), &*blocks[1].data()), (&[4.0][..], &[4.0][..]));
        assert_eq!((blocks[0].error, blocks[0].source), (0.0, Source::DATA));
        assert!(blocks[1].error > 0.0);
        assert!(r.tokens.next().is_none());
    }
}

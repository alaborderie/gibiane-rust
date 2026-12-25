//! `TRAC` and `DESS` without a screen: standalone SVG, PostScript or PNG files,
//! written only when `OPTI TRAC` asked for them.

mod png;

use crate::args::Args;
use crate::eval::Interp;
use crate::ops::io::element_values;
use crate::ops::objects::offsets;
use gibiane_core::mesh::{add, scale};
use gibiane_core::{Arrows, ElemField, Error, ErrorKind, NodeField, PlotDevice, Result, Shape, Value};
use std::collections::HashMap;
use std::fmt::Write as _;
use std::rc::Rc;

type Out = Result<Vec<Value>>;

const WIDTH: f64 = 800.0;
const HEIGHT: f64 = 600.0;
const MARGIN: f64 = 60.0;

struct Line {
    points: Vec<[f64; 2]>,
    color: [u8; 3],
}

/// A coloured face, with its distance towards the viewer.
struct Face {
    points: Vec<[f64; 2]>,
    color: [u8; 3],
    depth: f64,
}

#[derive(Default)]
struct Figure {
    /// Drawn first, farthest first.
    faces: Vec<Face>,
    lines: Vec<Line>,
    /// Text placed in pixel coordinates.
    labels: Vec<([f64; 2], String)>,
    title: String,
    /// Draws the colour scale of the faces.
    scale: bool,
}

/// A figure in pixels, `y` downwards.
struct Page {
    faces: Vec<(Vec<[f64; 2]>, [u8; 3])>,
    lines: Vec<(Vec<[f64; 2]>, [u8; 3])>,
}

/// A line of no length, which a stroke would not show.
fn is_dot(points: &[[f64; 2]]) -> bool {
    points.iter().all(|p| (p[0] - points[0][0]).abs() < 0.005 && (p[1] - points[0][1]).abs() < 0.005)
}

/// Blue, cyan, green, yellow, red for `t` from 0 to 1.
fn ramp(t: f64) -> [u8; 3] {
    let t = 4.0 * t.clamp(0.0, 1.0);
    let channel = |centre: f64| (255.0 * (1.5 - (t - centre).abs()).clamp(0.0, 1.0)).round() as u8;
    [channel(3.0), channel(2.0), channel(1.0)]
}

const UNDEFINED: [u8; 3] = [200, 200, 200];
const EDGE: [u8; 3] = [34, 34, 34];

fn rgb(color: &str) -> [u8; 3] {
    let channel = |k: usize| color.get(1 + 2 * k..3 + 2 * k).and_then(|h| u8::from_str_radix(h, 16).ok());
    [channel(0).unwrap_or(0), channel(1).unwrap_or(0), channel(2).unwrap_or(0)]
}

fn hex(c: [u8; 3]) -> String {
    format!("#{:02x}{:02x}{:02x}", c[0], c[1], c[2])
}

fn css(color: &str) -> &'static str {
    match color {
        "BLEU" => "#1f4fd8",
        "ROUG" => "#d8281f",
        "ROSE" => "#d81f8b",
        "VERT" => "#1f9d3a",
        "TURQ" | "CYAN" => "#0f9fa8",
        "JAUN" => "#b8960a",
        "BLAN" | "DEFA" | "NOIR" => "#222222",
        "VIOL" => "#6f2dbd",
        "ORAN" => "#e07b0a",
        "AZUR" | "OCEA" => "#2a7fbf",
        "OLIV" => "#6b7a1f",
        // Dark enough to be seen on a white page.
        "POUR" => "#b01e78",
        "BRUN" => "#8b4513",
        "BRIQ" => "#b22222",
        "CORA" => "#e8683c",
        "BEIG" => "#b59b6a",
        "OR" => "#c9a400",
        "MARI" => "#000080",
        "BOUT" => "#006400",
        "LIME" => "#5fbf00",
        "LAVA" => "#8f8fc8",
        "BRON" => "#b5851a",
        "KAKI" => "#a59a4a",
        "PEAU" => "#e08a98",
        "CARA" => "#b9773a",
        "INDI" => "#4b0082",
        _ => "#777777",
    }
}

fn escape(text: &str) -> String {
    // XML has no way to hold most control characters.
    let text: String = text.chars().filter(|&c| c >= ' ' || c == '\t').collect();
    text.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

impl Figure {
    /// Fits the drawing in the page, keeping the aspect ratio when `square`.
    fn layout(&self, square: bool) -> Page {
        let lines = self.lines.iter().map(|l| &l.points);
        let all = || lines.clone().chain(self.faces.iter().map(|f| &f.points)).flatten();
        // Half bounds and spans: the difference of two numbers may overflow.
        // Returns the start of an axis and its span, 0 when flat.
        let range = |k: usize| {
            let low = all().map(|p| p[k] / 2.0).fold(f64::INFINITY, f64::min);
            let high = all().map(|p| p[k] / 2.0).fold(f64::NEG_INFINITY, f64::max);
            // A few ulps apart is rounding noise, not a range to stretch.
            let noise = 4.0 * f64::EPSILON * low.abs().max(high.abs());
            let span = high - low;
            (low, if span > noise.max(1e-300) { span } else { 0.0 })
        };
        let (x, y) = (range(0), range(1));
        let (w, h) = (WIDTH - 2.0 * MARGIN, HEIGHT - 2.0 * MARGIN);
        let mut size = (x.1, y.1);
        if square {
            // One size per pixel for both axes, set by the true spans.
            let unit = (x.1 / w).max(y.1 / h);
            size = (unit * w, unit * h);
        }
        // Pixels from the start of an axis. A flat axis goes to the middle:
        // dividing what is left of its differences could leave the page.
        let along = |v: f64, axis: (f64, f64), size: f64, length: f64| {
            if axis.1 > 0.0 { (v / 2.0 - axis.0) / size * length } else { length / 2.0 }
        };
        let place =
            |p: &[f64; 2]| [MARGIN + along(p[0], x, size.0, w), HEIGHT - MARGIN - along(p[1], y, size.1, h)];
        let mut faces: Vec<&Face> = self.faces.iter().collect();
        faces.sort_by(|a, b| a.depth.total_cmp(&b.depth));
        let mut page = Page {
            faces: faces.iter().map(|f| (f.points.iter().map(place).collect(), f.color)).collect(),
            lines: self.lines.iter().map(|l| (l.points.iter().map(place).collect(), l.color)).collect(),
        };
        if self.scale {
            for i in 0..20 {
                let (x, low) = (WIDTH - 40.0, HEIGHT - MARGIN - 10.0 * f64::from(i));
                let points = vec![[x, low], [x + 16.0, low], [x + 16.0, low - 10.0], [x, low - 10.0]];
                page.faces.push((points, ramp((f64::from(i) + 0.5) / 20.0)));
            }
        }
        page
    }

    fn texts(&self) -> impl Iterator<Item = ([f64; 2], &str)> {
        let title = ([MARGIN, 24.0], self.title.as_str());
        std::iter::once(title).chain(self.labels.iter().map(|(at, s)| (*at, s.as_str())))
    }

    fn svg(&self, square: bool) -> String {
        let mut out = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{WIDTH}\" height=\"{HEIGHT}\" viewBox=\"0 0 {WIDTH} {HEIGHT}\">\n<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n"
        );
        let join = |points: &[[f64; 2]]| {
            let points: Vec<String> = points.iter().map(|p| format!("{:.2},{:.2}", p[0], p[1])).collect();
            points.join(" ")
        };
        let page = self.layout(square);
        for (points, color) in &page.faces {
            let _ = writeln!(
                out,
                "<polygon fill=\"{}\" stroke=\"{}\" stroke-width=\"0.5\" points=\"{}\"/>",
                hex(*color),
                hex(EDGE),
                join(points)
            );
        }
        for (points, color) in &page.lines {
            let color = hex(*color);
            let _ = if is_dot(points) {
                let p = points[0];
                writeln!(out, "<circle cx=\"{:.2}\" cy=\"{:.2}\" r=\"2\" fill=\"{color}\"/>", p[0], p[1])
            } else {
                writeln!(out, "<polyline fill=\"none\" stroke=\"{color}\" points=\"{}\"/>", join(points))
            };
        }
        for (at, s) in self.texts() {
            let _ = writeln!(
                out,
                "<text x=\"{}\" y=\"{}\" font-family=\"sans-serif\" font-size=\"13\">{}</text>",
                at[0],
                at[1],
                escape(s)
            );
        }
        out.push_str("</svg>\n");
        out
    }

    /// The same page as an encapsulated PostScript file, `y` upwards.
    fn postscript(&self, square: bool) -> String {
        let mut out = format!(
            "%!PS-Adobe-3.0 EPSF-3.0\n%%BoundingBox: 0 0 {WIDTH} {HEIGHT}\n/Helvetica findfont 13 scalefont setfont\n"
        );
        let color = |c: [u8; 3]| {
            let c = c.map(|v| f64::from(v) / 255.0);
            format!("{:.3} {:.3} {:.3} setrgbcolor", c[0], c[1], c[2])
        };
        let path = |points: &[[f64; 2]]| {
            let mut path = String::from("newpath");
            for (i, p) in points.iter().enumerate() {
                let verb = if i == 0 { "moveto" } else { "lineto" };
                let _ = write!(path, " {:.2} {:.2} {verb}", p[0], HEIGHT - p[1]);
            }
            path
        };
        let page = self.layout(square);
        for (points, fill) in &page.faces {
            let _ = writeln!(
                out,
                "{} {} closepath gsave fill grestore {} 0.5 setlinewidth stroke 1 setlinewidth",
                color(*fill),
                path(points),
                color(EDGE)
            );
        }
        for (points, stroke) in &page.lines {
            let _ = if is_dot(points) {
                let p = points[0];
                writeln!(out, "{} newpath {:.2} {:.2} 2 0 360 arc fill", color(*stroke), p[0], HEIGHT - p[1])
            } else {
                writeln!(out, "{} {} stroke", color(*stroke), path(points))
            };
        }
        out.push_str("0 0 0 setrgbcolor\n");
        for (at, s) in self.texts() {
            let mut text = String::new();
            for c in s.chars() {
                match c {
                    '(' | ')' | '\\' => text.extend(['\\', c]),
                    ' '..='~' => text.push(c),
                    _ => text.push('?'),
                }
            }
            let _ = writeln!(out, "{:.2} {:.2} moveto ({text}) show", at[0], HEIGHT - at[1]);
        }
        out.push_str("showpage\n%%EOF\n");
        out
    }

    /// The same page as pixels. There is no font: titles and labels are left out.
    fn png(&self, square: bool) -> Vec<u8> {
        let mut image = png::Image::new(WIDTH as usize, HEIGHT as usize);
        let page = self.layout(square);
        for (points, color) in &page.faces {
            image.fill(points, *color);
            let closed: Vec<_> = points.iter().chain(points.first()).copied().collect();
            image.stroke(&closed, EDGE);
        }
        for (points, color) in &page.lines {
            if is_dot(points) {
                let [x, y] = points[0];
                image.fill(
                    &[[x - 2.0, y - 2.0], [x + 2.0, y - 2.0], [x + 2.0, y + 2.0], [x - 2.0, y + 2.0]],
                    *color,
                );
            } else {
                image.stroke(points, *color);
            }
        }
        image.encode()
    }
}

/// Writes the next figure: the named file first, then `name_2.svg`, and so on.
fn save(it: &mut Interp, figure: &Figure, square: bool) -> Result<()> {
    let Some(device) = it.options.plot_device else {
        it.warn("TRAC et DESS sont ignores : donner OPTI TRAC 'SVG' ou 'PSC' pour ecrire des fichiers");
        return Ok(());
    };
    let (extension, bytes) = match device {
        PlotDevice::Svg => ("svg", figure.svg(square).into_bytes()),
        PlotDevice::PostScript => ("ps", figure.postscript(square).into_bytes()),
        PlotDevice::Png => {
            if figure.texts().any(|(_, s)| !s.is_empty()) {
                it.warn("trace PNG : les titres et legendes ne sont pas ecrits ; utiliser 'SVG' ou 'PSC'");
            }
            ("png", figure.png(square))
        }
    };
    let path = it.options.plot_file.clone().unwrap_or_else(|| format!("trace.{extension}"));
    let path = fitted(path, device);
    it.options.plots += 1;
    let path = match it.options.plots {
        1 => path,
        n => {
            let file = std::path::Path::new(&path);
            match file.extension().and_then(|e| e.to_str()) {
                Some(e) => format!("{}_{n}.{e}", &path[..path.len() - e.len() - 1]),
                None => format!("{path}_{n}.{extension}"),
            }
        }
    };
    std::fs::write(&path, bytes)
        .map_err(|e| Error::new(ErrorKind::Value, format!("ecriture de {path} impossible : {e}")))
}

/// The path with the extension of another format replaced by that of the
/// device: a file named `.svg` never receives PostScript, nor the reverse.
fn fitted(path: String, device: PlotDevice) -> String {
    let Some((stem, extension)) = path.rsplit_once('.') else { return path };
    let (own, wanted): (&[&str], &str) = match device {
        PlotDevice::Svg => (&["svg"], "svg"),
        PlotDevice::PostScript => (&["ps", "eps"], "ps"),
        PlotDevice::Png => (&["png"], "png"),
    };
    let lower = extension.to_ascii_lowercase();
    let foreign = ["svg", "ps", "eps", "png"].contains(&lower.as_str()) && !own.contains(&lower.as_str());
    if foreign { format!("{stem}.{wanted}") } else { path }
}

/// Orthographic view in 2D, isometric view in 3D. The page is fitted to what
/// comes out, so 3D points are shrunk first: the sums below then stay finite.
fn view(dim: usize, p: [f64; 3]) -> [f64; 2] {
    if dim < 3 {
        return [p[0], p[1]];
    }
    let (c, s) = (30f64.to_radians().cos(), 0.5);
    let p = p.map(|v| v / 4.0);
    [c * (p[0] - p[1]), p[2] + s * (p[0] + p[1])]
}

fn position(it: &Interp, shape: &Shape, n: usize) -> [f64; 3] {
    let moved = shape.field.as_ref().map_or([0.0; 3], |f| {
        let names: &[&str] = if f.comp("UR").is_some() { &["UR", "UZ"] } else { &["UX", "UY", "UZ"] };
        let comps: Vec<String> = names.iter().map(|s| (*s).to_owned()).collect();
        offsets(f, &comps, n)
    });
    add(it.nodes.xyz(n), scale(moved, shape.factor))
}

fn shape_lines(it: &Interp, shape: &Shape, out: &mut Vec<Line>) {
    let place = |n: usize| view(it.options.dim, position(it, shape, n));
    for zone in &shape.mesh.zones {
        let color = rgb(css(if shape.color.is_empty() { &zone.color } else { &shape.color }));
        for element in zone.elements() {
            if zone.kind.dim() == 0 {
                let p = place(element[0]);
                out.push(Line { points: vec![p, p], color });
            }
            for edge in zone.kind.edges() {
                out.push(Line { points: edge.iter().map(|&i| place(element[i])).collect(), color });
            }
        }
    }
}

/// The arrows of a `VECTEUR`, from the nodes where `shape` puts them.
fn arrow_lines(it: &mut Interp, vectors: &[Arrows], shape: Option<&Shape>, out: &mut Vec<Line>) {
    for arrows in vectors {
        if !arrows.comps.iter().any(|c| arrows.field.comp(c).is_some()) {
            it.warn("TRAC : le champ n'a aucune des composantes du VECTEUR");
        }
        for n in arrows.field.nodes() {
            let from = shape.map_or_else(|| it.nodes.xyz(n), |s| position(it, s, n));
            // Components along r and z are the two axes of the plane.
            let to = add(from, scale(offsets(&arrows.field, &arrows.comps, n), arrows.factor));
            // A negative factor makes the arrow end at the node instead.
            let (from, to) = if arrows.factor < 0.0 { (to, from) } else { (from, to) };
            let (a, b) = (view(it.options.dim, from), view(it.options.dim, to));
            let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
            let barb = |side: f64| [b[0] - 0.2 * dx - side * 0.1 * dy, b[1] - 0.2 * dy + side * 0.1 * dx];
            let color = rgb(css(&arrows.color));
            out.push(Line { points: vec![a, b, barb(1.0)], color });
            out.push(Line { points: vec![b, barb(-1.0)], color });
        }
    }
}

/// The field that colours a plot: the first component of a `CHPOINT` or a
/// `MCHAML`.
enum Paint {
    Nodes(Rc<NodeField>),
    Elements(Rc<ElemField>),
}

/// Flat colours per face: the mean of the nodal values on its outline, or of
/// the element. Solids show the faces that only one element holds.
fn paint(it: &Interp, shapes: &[Shape], field: &Paint, figure: &mut Figure) -> Result<()> {
    let component = match field {
        Paint::Nodes(f) => f.comps.first().map(|c| c.0.clone()),
        Paint::Elements(f) => f.component_names().into_iter().next(),
    }
    .ok_or_else(|| Error::operand("TRAC : champ sans composante"))?;
    // Outline, its value, and the shape it belongs to.
    let mut items: Vec<(usize, usize, Vec<usize>, Option<f64>)> = Vec::new();
    for (s, shape) in shapes.iter().enumerate() {
        let means = match field {
            Paint::Elements(f) => element_values(&shape.mesh, f, &component),
            Paint::Nodes(_) => Vec::new(),
        };
        let mut sides: HashMap<Vec<usize>, usize> = HashMap::new();
        let mut outlines = Vec::new();
        let mut index = 0;
        for zone in &shape.mesh.zones {
            for element in zone.elements() {
                let pick = |local: &[usize]| -> Vec<usize> { local.iter().map(|&i| element[i]).collect() };
                match zone.kind.dim() {
                    3 => {
                        for face in zone.kind.without_centres().faces() {
                            let nodes = pick(face);
                            let mut key = nodes.clone();
                            key.sort_unstable();
                            *sides.entry(key).or_insert(0) += 1;
                            outlines.push((2, nodes, index, true));
                        }
                    }
                    // The centre of a surface is not on its outline.
                    dim => {
                        let outline = &element[..zone.kind.without_centres().nodes()];
                        outlines.push((dim, outline.to_vec(), index, false));
                    }
                }
                index += 1;
            }
        }
        for (dim, nodes, element, is_side) in outlines {
            if is_side {
                let mut key = nodes.clone();
                key.sort_unstable();
                if sides[&key] > 1 {
                    continue;
                }
            }
            let value = match field {
                Paint::Elements(_) => means[element],
                Paint::Nodes(f) => {
                    let found: Vec<f64> = f
                        .comp(&component)
                        .map_or_else(Vec::new, |v| nodes.iter().filter_map(|n| v.get(n).copied()).collect());
                    (!found.is_empty()).then(|| found.iter().map(|v| v / found.len() as f64).sum())
                }
            };
            items.push((s, dim, nodes, value));
        }
    }
    let values = items.iter().filter_map(|i| i.3);
    let low = values.clone().fold(f64::INFINITY, f64::min);
    let high = values.fold(f64::NEG_INFINITY, f64::max);
    if low > high {
        return Err(Error::operand(format!("TRAC : {component} n'est defini nulle part sur ce maillage")));
    }
    let span = high / 2.0 - low / 2.0;
    for (s, dim, nodes, value) in items {
        let points: Vec<[f64; 3]> = nodes.iter().map(|&n| position(it, &shapes[s], n)).collect();
        let color =
            value.map_or(UNDEFINED, |v| ramp(if span > 0.0 { (v / 2.0 - low / 2.0) / span } else { 0.5 }));
        // The isometric view looks along (1, 1, -1).
        let depth = if it.options.dim < 3 {
            0.0
        } else {
            points.iter().map(|p| (p[2] / 4.0 - p[0] / 4.0 - p[1] / 4.0) / points.len() as f64).sum()
        };
        let points: Vec<[f64; 2]> = points.iter().map(|&p| view(it.options.dim, p)).collect();
        match dim {
            // A point is a line of no length, drawn as a dot.
            0 => figure.lines.push(Line { points: vec![points[0]; 2], color }),
            1 => figure.lines.push(Line { points, color }),
            _ => figure.faces.push(Face { points, color, depth }),
        }
    }
    figure.scale = true;
    figure.labels.push(([WIDTH - 200.0, 24.0], format!("{component} : {low:e} a {high:e}")));
    Ok(())
}

/// `TRAC`: meshes, deformed shapes, vectors, and a field that colours them.
pub fn draw(it: &mut Interp, args: &mut Args) -> Out {
    // Nothing is checked unless a file is wanted: batch runs must not fail here.
    if it.options.plot_device.is_none() {
        args.take_all();
        return save(it, &Figure::default(), true).map(|()| Vec::new());
    }
    let mut figure = Figure { title: it.title.clone(), ..Figure::default() };
    let mut shapes = Vec::new();
    let mut painted = None;
    for item in args.take_all() {
        match &item.value {
            Value::Mesh(mesh) => {
                // No colour of its own: each zone keeps its colour.
                let (mesh, color) = (mesh.clone(), String::new());
                shapes.push(Shape { mesh, field: None, factor: 0.0, color, arrows: Vec::new() });
            }
            Value::Deformed(list) => {
                for shape in list.iter() {
                    arrow_lines(it, &shape.arrows, Some(shape), &mut figure.lines);
                    shapes.push(shape.clone());
                }
            }
            Value::NodeField(f) => painted = Some(Paint::Nodes(f.clone())),
            Value::ElemField(f) => painted = Some(Paint::Elements(f.clone())),
            Value::Vectors(vectors) => arrow_lines(it, vectors, None, &mut figure.lines),
            // Titles; models and viewpoints are not drawn.
            Value::Word(w) if w.contains(char::is_whitespace) => figure.title = w.trim_end().to_owned(),
            _ => {}
        }
    }
    match painted {
        Some(_) if shapes.is_empty() => {
            return Err(Error::operand("TRAC : un champ se trace sur un MAILLAGE ou une DEFORME"));
        }
        Some(field) => paint(it, &shapes, &field, &mut figure)?,
        None => shapes.iter().for_each(|s| shape_lines(it, s, &mut figure.lines)),
    }
    if figure.lines.is_empty() && figure.faces.is_empty() {
        return Err(Error::operand("TRAC : rien a tracer (MAILLAGE, DEFORME ou VECTEUR)"));
    }
    save(it, &figure, true)?;
    Ok(Vec::new())
}

/// `DESS`: curves of one or more `EVOLUTIO`.
pub fn graph(it: &mut Interp, args: &mut Args) -> Out {
    let mut figure = Figure { title: it.title.clone(), ..Figure::default() };
    let evolutions: Vec<_> = std::iter::from_fn(|| args.evolution()).collect();
    args.take_all();
    if it.options.plot_device.is_none() {
        return save(it, &figure, false).map(|()| Vec::new());
    }
    const PALETTE: [&str; 6] = ["#1f4fd8", "#d8281f", "#1f9d3a", "#e07b0a", "#6f2dbd", "#222222"];
    // A curve without points has nothing to draw, name or bound.
    let curves: Vec<_> =
        evolutions.iter().flat_map(|e| &e.curves).filter(|c| !c.x.is_empty() && !c.y.is_empty()).collect();
    for (i, c) in curves.iter().enumerate() {
        let points = c.x.iter().zip(&c.y).map(|(&x, &y)| [x, y]).collect();
        let color = if c.color.is_empty() { PALETTE[i % PALETTE.len()] } else { css(&c.color) };
        figure.lines.push(Line { points, color: rgb(color) });
        figure.labels.push(([WIDTH - 200.0, 24.0 + 16.0 * i as f64], format!("{} / {}", c.y_name, c.x_name)));
    }
    let values = |pick: fn(&gibiane_core::Curve) -> &Vec<f64>| {
        let all = curves.iter().flat_map(|c| pick(c).iter().copied());
        (all.clone().fold(f64::INFINITY, f64::min), all.fold(f64::NEG_INFINITY, f64::max))
    };
    if curves.is_empty() {
        return Err(Error::operand("DESS attend une EVOLUTIO non vide"));
    }
    let ((x0, x1), (y0, y1)) = (values(|c| &c.x), values(|c| &c.y));
    figure.labels.push(([MARGIN, HEIGHT - 20.0], format!("abscisses : {x0} a {x1}")));
    figure.labels.push(([WIDTH / 2.0, HEIGHT - 20.0], format!("ordonnees : {y0} a {y1}")));
    save(it, &figure, false)?;
    Ok(Vec::new())
}

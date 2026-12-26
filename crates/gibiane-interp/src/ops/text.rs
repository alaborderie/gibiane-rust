use crate::args::{Args, Item, number, short};
use crate::eval::Interp;
use gibiane_core::format::{Format, default_real, scientific};
use gibiane_core::matrix::{primal_name, primal_of};
use gibiane_core::{ElemKind, Error, ErrorKind, Key, Options, PlotDevice, Result, SortFormat, Space, Value};
use std::collections::HashSet;
use std::rc::Rc;

type Out = Result<Vec<Value>>;

/// Options that only concern graphics, files or tuning. They are recorded and
/// have no effect on results.
const WITHOUT_EFFECT: &[&str] = &[
    "EPTR", "ISOV", "OEIL", "IMPI", "NIVE", "LANG", "IMPR", "CADR", "POTR", "COSC", "DEBU", "ERMA", "ERRE",
    "LOCA", "PARA", "ASSI", "NGMA", "EPSI", "ZERO", "INCO", "VERI", "FOLD", "NORM",
];

/// Precisions `OPTI PREC` takes: a relative tolerance between numbers.
fn is_precision(v: f64) -> bool {
    v > 0.0 && v < 1.0
}

/// The value among `names` that `item` is, in full or by its first four letters,
/// shortened to them. `ITERBOGUS` is not `ITERATIVE`.
fn choice(item: &Item, names: &[&'static str]) -> Option<&'static str> {
    let word = item.as_word()?.trim_end().to_uppercase();
    names.iter().find(|n| **n == word || n[..4] == word).map(|n| &n[..4])
}

pub fn options(it: &mut Interp, args: &mut Args) -> Out {
    if args.items.is_empty() {
        return Err(args.missing("MOT"));
    }
    let mut results = Vec::new();
    while let Some(item) = args.pop() {
        let Some(key) = item.as_word().map(short) else {
            return Err(Error::operand(format!("on attend un nom d'option, pas {}", item.describe())));
        };
        if key == "CONF" {
            // `OPTI CONF c` restores; `c = OPTI CONF` takes the snapshot.
            match args.items.first().map(|i| &i.value) {
                Some(Value::Configur(_)) => {
                    let Some(Value::Configur(saved)) = args.pop().map(|i| i.value) else {
                        unreachable!("the first item is a CONFIGUR")
                    };
                    restore_options(it, &saved);
                }
                Some(Value::Positions(_)) => {
                    return Err(Error::operand(
                        "OPTI CONF attend les options de OPTI CONF, pas la configuration de FORME",
                    ));
                }
                _ => results.push(Value::Configur(Rc::new(it.options.clone()))),
            }
            continue;
        }
        let mut value = args.pop().ok_or_else(|| Error::operand(format!("option {key} sans valeur")))?;
        // `OPTI SAUV FORMAT 'file'`: only the text format exists here. A format
        // of `SORT` may also be named. These words are read whole, so that a
        // file such as `format.sauv` stays a file.
        if ["SORT", "SAUV", "REST"].contains(&key.as_str()) {
            if key == "SORT" {
                it.options.sort_format = None;
            }
            while let Some(word) = value.as_word().map(str::trim_end) {
                let format = SortFormat::ALL.into_iter().find(|f| key == "SORT" && f.name() == word);
                if format.is_some() {
                    it.options.sort_format = format;
                } else if word != "FORM" && word != "FORMAT" {
                    break;
                }
                value = args.pop().ok_or_else(|| Error::operand(format!("option {key} sans fichier")))?;
            }
        }
        let refused = || Error::value(format!("option {key} : valeur refusee : {}", value.describe()));
        match key.as_str() {
            "DIME" => match value.value {
                Value::Int(n @ 1..=3) => it.options.set_dim(n as usize),
                _ => return Err(refused()),
            },
            "ELEM" => {
                let name = value.as_word().map(short).ok_or_else(refused)?;
                let kind = ElemKind::from_name(&name)
                    .ok_or_else(|| Error::unsupported(format!("OPTI ELEM {name}{}", hint(&name))))?;
                if kind.has_centres() {
                    return Err(Error::unsupported(format!("OPTI ELEM {name} : le creer par CHAN 'QUAF'")));
                }
                it.options.elem = Some(kind);
            }
            "MODE" => it.options.space = mode(it, args, &value)?,
            "ECHO" => match value.value {
                Value::Int(n) => it.options.echo = n,
                _ => return Err(refused()),
            },
            "DENS" => match number(&value) {
                Some(d) if d > 0.0 => it.options.density = d,
                _ => return Err(refused()),
            },
            "COUL" => it.options.color = value.as_word().map(short).ok_or_else(refused)?,
            "SORT" => it.options.sort_file = Some(path(&value).ok_or_else(refused)?),
            "SAUV" => it.options.save_file = Some(path(&value).ok_or_else(refused)?),
            "REST" => it.options.restore_file = Some(path(&value).ok_or_else(refused)?),
            "LECT" => it.options.lect_file = Some(path(&value).ok_or_else(refused)?),
            "ACQU" => {
                it.options.acqu_file = Some(path(&value).ok_or_else(refused)?);
                // Reading starts again at the top of the file.
                it.input = None;
            }
            "RESO" => match choice(&value, &["DIRECTE", "ITERATIVE"]) {
                Some("DIRE") => it.options.iterative = false,
                Some("ITER") => {
                    it.options.iterative = true;
                    it.warn("OPTI RESO ITERATIVE : seul RESO itere, les autres operateurs restent directs");
                }
                _ => return Err(refused()),
            },
            "PREC" => match number(&value) {
                Some(p) if is_precision(p) => {
                    it.options.precision = p;
                    if p != Options::default().precision {
                        it.warn("OPTI PREC : valeur rendue par VALE, sans effet sur les operateurs");
                    }
                }
                _ => return Err(refused()),
            },
            "INCO" => {
                let dual = args.pop();
                let names = |v: &Value| match v {
                    Value::Words(list) => Some(list.to_vec()),
                    Value::Word(word) => Some(vec![word.to_string()]),
                    _ => None,
                };
                let dual = dual.as_ref().and_then(|i| match (&value.value, &i.value) {
                    (Value::Words(_), Value::Words(_)) | (Value::Word(_), Value::Word(_)) => names(&i.value),
                    _ => None,
                });
                let pair = names(&value.value).zip(dual).filter(|(p, d)| p.len() == d.len() && !p.is_empty());
                let Some((primal, dual)) = pair else {
                    return Err(Error::operand(
                        "option INCO : on attend les inconnues primales puis duales (2 MOT ou 2 LISTMOTS \
                         de meme longueur)",
                    ));
                };
                for list in [primal, dual] {
                    let mut seen = HashSet::new();
                    if !list.iter().all(|n| !n.trim().is_empty() && seen.insert(n.trim_end())) {
                        return Err(Error::value("option INCO : noms vides ou repetes dans les inconnues"));
                    }
                }
                it.warn("OPTI INCO : sans effet, les noms d'inconnues restent ceux du moteur");
                it.options.ignored.retain(|o| o.0 != key);
                it.options.ignored.push((key, value.describe()));
            }
            "NORM" => {
                let name = normalisation(it, args, &value)?;
                it.options.ignored.retain(|o| o.0 != key);
                it.options.ignored.push((key, name.into()));
            }
            "ERRE" => {
                let names = ["FATAL", "NORMAL", "CONTROLE", "IGNORE"];
                let name = choice(&value, &names).ok_or_else(refused)?;
                // The first error stops the program.
                if ["CONT", "IGNO"].contains(&name) {
                    it.warn(format!("OPTI ERRE {name} : une erreur arrete quand meme le programme"));
                }
                it.options.ignored.retain(|o| o.0 != key);
                it.options.ignored.push((key, name.into()));
            }
            "FTRA" => set_plot_file(it, Some(path(&value).ok_or_else(refused)?)),
            "TRAC" => {
                // A device, or a path whose extension names it; other devices
                // turn drawing off.
                let text = path(&value).ok_or_else(refused)?;
                let lower = text.to_lowercase();
                if lower.ends_with(".svg") {
                    it.options.plot_device = Some(PlotDevice::Svg);
                    set_plot_file(it, Some(text));
                } else if lower.ends_with(".png") {
                    it.options.plot_device = Some(PlotDevice::Png);
                    set_plot_file(it, Some(text));
                } else if lower.ends_with(".ps") || lower.ends_with(".eps") {
                    it.options.plot_device = Some(PlotDevice::PostScript);
                    set_plot_file(it, Some(text));
                } else {
                    it.options.plot_device = [PlotDevice::Svg, PlotDevice::PostScript, PlotDevice::Png]
                        .into_iter()
                        .find(|d| d.name().eq_ignore_ascii_case(&text));
                }
            }
            _ if WITHOUT_EFFECT.contains(&key.as_str()) => {
                it.options.ignored.retain(|o| o.0 != key);
                it.options.ignored.push((key, value.describe()));
            }
            _ => return Err(Error::unsupported(format!("option {key}"))),
        }
    }
    Ok(results)
}

/// Whether `OPTI` directives can lead to these options. Dimension 0, before
/// `OPTI DIME`, keeps the initial mode.
pub(super) fn settable(o: &Options) -> bool {
    let space = if o.dim == 0 { o.space == Options::default().space } else { o.space.dim() == o.dim };
    let files = [&o.sort_file, &o.save_file, &o.restore_file, &o.acqu_file, &o.lect_file, &o.plot_file];
    o.dim <= 3
        && space
        && o.density.is_finite()
        && o.density >= 0.0
        && is_precision(o.precision)
        && short(&o.color) == o.color
        && o.ignored.iter().all(|(key, _)| WITHOUT_EFFECT.contains(&key.as_str()))
        && files.into_iter().flatten().all(|f| !f.is_empty() && f.trim_end() == f)
}

/// `OPTI NORM 'AUTO' | 'ANNU' | names factors (names factors)`: units of the
/// unknowns, then of their duals, in the factorised matrix. The solver always
/// balances its rows, so none of them changes a result; what is asked for is
/// checked and its absence of effect told.
fn normalisation(it: &mut Interp, args: &mut Args, value: &Item) -> Result<&'static str> {
    let without_effect = "OPTI NORM : sans effet, le solveur equilibre toujours la matrice";
    if value.as_word().is_some() {
        return match choice(value, &["ANNU", "AUTO"]) {
            Some("ANNU") => Ok("ANNU"),
            Some("AUTO") => {
                it.warn(without_effect);
                Ok("AUTO")
            }
            _ => Err(Error::value(format!("option NORM : valeur refusee : {}", value.describe()))),
        };
    }
    let check = |names: &Value, factors: Option<Item>, known: fn(&str) -> bool| {
        let (Value::Words(names), Some(Value::Reals(factors))) = (names, factors.map(|i| i.value)) else {
            return Err(Error::operand("option NORM : on attend un LISTMOTS puis un LISTREEL"));
        };
        if names.is_empty() || names.len() != factors.len() {
            return Err(Error::value("option NORM : il faut un facteur par inconnue"));
        }
        if let Some(name) = names.iter().find(|n| !known(n.trim_end())) {
            return Err(Error::value(format!("option NORM : inconnue {name} non reconnue")));
        }
        if !factors.iter().all(|f| f.is_finite() && *f > 0.0) {
            return Err(Error::value("option NORM : un facteur doit etre positif"));
        }
        Ok(())
    };
    check(&value.value, args.pop(), |n| primal_name(n).is_some())?;
    if matches!(args.items.first().map(|i| &i.value), Some(Value::Words(_))) {
        let names = args.need_words()?;
        check(&Value::Words(names), args.pop(), |n| primal_of(n).is_some())?;
    }
    it.warn(without_effect);
    Ok("LISTE")
}

/// A file name: a word that is not blank.
fn path(value: &Item) -> Option<String> {
    value.as_word().map(str::trim_end).filter(|w| !w.is_empty()).map(str::to_owned)
}

/// A new drawing file starts its numbering again.
fn set_plot_file(it: &mut Interp, file: Option<String>) {
    if it.options.plot_file != file {
        it.options.plot_file = file;
        it.options.plots = 0;
    }
}

/// `OPTI CONF c`: every option as it was; what was already written or read is
/// not forgotten unless the file changes.
fn restore_options(it: &mut Interp, saved: &Options) {
    let plots = if it.options.plot_file == saved.plot_file { it.options.plots } else { 0 };
    if it.options.acqu_file != saved.acqu_file {
        it.input = None;
    }
    it.options = Options { plots, ..saved.clone() };
}

/// `TET10` and `CUB20`, common elsewhere, are not Gibiane names. Words arrive here
/// cut to four letters.
pub(super) fn hint(name: &str) -> &'static str {
    match name {
        "TET1" => " (le tetraedre a 10 noeuds s'appelle TE10)",
        "CUB2" => " (le cube a 20 noeuds s'appelle CU20)",
        _ => "",
    }
}

fn mode(it: &Interp, args: &mut Args, value: &Item) -> Result<Space> {
    let name = value.as_word().map(short).ok_or_else(|| Error::operand("option MODE sans nom de mode"))?;
    let dim = it.options.dim;
    let space = match name.as_str() {
        "TRID" => Space::Solid,
        "AXIS" => Space::Axisymmetric,
        // Plane strain is the default plane mode.
        "PLAN" => match args.keyword(&["CONT", "DEFO", "GENE"]) {
            Some("CONT") => Space::PlaneStress,
            // `P1` serves every model that names no other point after `DPGE`.
            Some("GENE") => Space::GeneralizedPlaneStrain(match args.items.first().map(|i| &i.value) {
                Some(&Value::Point(pole)) => {
                    args.pop();
                    Some(pole)
                }
                _ => None,
            }),
            _ => Space::PlaneStrain,
        },
        "FOUR" => match args.items.first().map(|i| &i.value) {
            Some(Value::Int(n)) => {
                let rank = u16::try_from(*n)
                    .map_err(|_| Error::value(format!("OPTI MODE FOUR : harmonique {n} impossible")))?;
                args.pop();
                Space::Fourier(rank)
            }
            _ => return Err(Error::unsupported("OPTI MODE FOUR sans le rang ENTIER d'un harmonique")),
        },
        other => return Err(Error::unsupported(format!("OPTI MODE {other}"))),
    };
    if space.dim() != dim {
        return Err(Error::value(format!("OPTI MODE {name} impossible en dimension {dim}")));
    }
    Ok(space)
}

pub fn option_value(it: &mut Interp, args: &mut Args) -> Out {
    let key = short(&args.need_word()?);
    Ok(vec![match key.as_str() {
        "DIME" => Value::Int(it.options.dim as i64),
        "ELEM" => Value::word(it.options.elem.map_or("", ElemKind::name)),
        "MODE" => Value::word(it.options.space.name()),
        "ECHO" => Value::Int(it.options.echo),
        "DENS" => Value::real(it.options.density),
        "COUL" => Value::word(&it.options.color),
        "PREC" => Value::real(it.options.precision),
        "RESO" => Value::word(if it.options.iterative { "ITERATIVE" } else { "DIRECTE" }),
        "SORT" => file_word(&it.options.sort_file),
        "SAUV" => file_word(&it.options.save_file),
        "REST" => file_word(&it.options.restore_file),
        "ACQU" => file_word(&it.options.acqu_file),
        "LECT" => file_word(&it.options.lect_file),
        "FTRA" => file_word(&it.options.plot_file),
        "TRAC" => Value::word(it.options.plot_device.map_or("", PlotDevice::name)),
        _ => return Err(Error::unsupported(format!("VALE {key}"))),
    }])
}

fn file_word(path: &Option<String>) -> Value {
    Value::word(path.as_deref().unwrap_or(""))
}

fn logical(b: bool) -> &'static str {
    if b { "VRAI" } else { "FAUX" }
}

pub fn message(it: &mut Interp, args: &mut Args) -> Out {
    let parts: Vec<String> = args
        .take_all()
        .iter()
        .map(|item| {
            Ok(match &item.value {
                Value::Word(w) => w.to_string(),
                Value::Int(v) => v.to_string(),
                Value::Real(v) => default_real(v.value()),
                Value::Bool(b) => logical(*b).to_owned(),
                _ => {
                    return Err(Error::operand(format!(
                        "MESS n'affiche que ENTIER, FLOTTANT, MOT et LOGIQUE, pas {}",
                        item.describe()
                    )));
                }
            })
        })
        .collect::<Result<_>>()?;
    it.print(&format!(" {}", parts.join(" ")));
    Ok(Vec::new())
}

/// `CHAI`: concatenation, with FORTRAN formats and column alignment.
pub fn concatenate(_: &mut Interp, args: &mut Args) -> Out {
    let mut items = args.take_all().into_iter().peekable();
    let mut format: Option<Format> = None;
    let mut out = String::new();
    while let Some(item) = items.next() {
        if item.as_word().is_some_and(|w| short(w) == "FORM") {
            let is_format = |i: &Item| i.as_word().is_some_and(|w| w.trim_start().starts_with('('));
            if let Some(text) = items.next_if(is_format) {
                format = Some(Format::parse(text.as_word().unwrap_or_default())?);
                continue;
            }
        }
        let text = match &item.value {
            Value::Word(w) if item.as_word().is_some() => w.to_string(),
            Value::Int(v) => match &format {
                Some(f) if f.applies_to_ints() => f.pad(&v.to_string()),
                _ => v.to_string(),
            },
            Value::Real(v) => match &format {
                Some(f) if f.applies_to_reals() => f.real(v.value()),
                _ => format!("{:>12}", default_real(v.value())),
            },
            Value::Bool(b) => logical(*b).to_owned(),
            _ => return Err(Error::operand(format!("CHAI refuse {}", item.describe()))),
        };
        let Some(symbol) = items.next_if(|i| i.is_symbol("*") || i.is_symbol("/")) else {
            out.push_str(&text);
            continue;
        };
        let column = match items.next().map(|i| i.value) {
            Some(Value::Int(n @ 1..=512)) => n as usize,
            _ => return Err(Error::operand("on attend un numero de colonne de 1 a 512 apres * ou /")),
        };
        let text = text.trim_start();
        let start =
            if symbol.is_symbol("*") { column.saturating_sub(text.chars().count()) } else { column - 1 };
        while out.chars().count() < start {
            out.push(' ');
        }
        out.push_str(text);
    }
    Ok(vec![Value::word(&out)])
}

pub fn word(_: &mut Interp, args: &mut Args) -> Out {
    let item = args.pop().ok_or_else(|| args.missing("MOT"))?;
    Ok(vec![match &item.value {
        Value::Word(w) => Value::Word(w.clone()),
        // `MOT PASAPAS` names a procedure without calling it.
        Value::Procedure(p) => Value::word(&p.name),
        _ => return Err(Error::operand(format!("on attend un MOT, pas {}", item.describe()))),
    }])
}

pub fn type_of(_: &mut Interp, args: &mut Args) -> Out {
    let item = args.pop().ok_or_else(|| args.missing("objet"))?;
    Ok(vec![Value::word(item.value.type_name())])
}

pub fn title(it: &mut Interp, args: &mut Args) -> Out {
    let Some(Value::Word(text)) = concatenate(it, args)?.pop() else {
        return Ok(Vec::new());
    };
    it.title = text.to_string();
    Ok(Vec::new())
}

pub fn skip(it: &mut Interp, args: &mut Args) -> Out {
    let count = args.int().unwrap_or(1).clamp(0, 100);
    if args.keyword(&["LIGN", "PAGE"]).is_none() && !args.items.is_empty() {
        return Err(args.missing("LIGN ou PAGE"));
    }
    for _ in 0..count {
        it.print("");
    }
    Ok(Vec::new())
}

/// `VENV 'NAME'`: value of an environment variable, one blank if it is not set.
/// Blanks in the name do not count.
pub fn environment(_: &mut Interp, args: &mut Args) -> Out {
    let word = args.need_word()?;
    if word.chars().count() > 256 {
        return Err(Error::value("VENV : nom de plus de 256 caracteres"));
    }
    let name: String = word.chars().filter(|c| *c != ' ').collect();
    let plain = name.chars().all(|c| c.is_ascii_alphanumeric() || c == '_');
    if name.is_empty() || !plain || name.starts_with(|c: char| c.is_ascii_digit()) {
        return Err(Error::value(format!("VENV : '{word}' n'est pas un nom de variable d'environnement")));
    }
    match std::env::var(&name) {
        Ok(value) => Ok(vec![Value::word(&value)]),
        Err(std::env::VarError::NotPresent) => Ok(vec![Value::word(" ")]),
        Err(_) => Err(Error::value(format!("VENV : la valeur de {name} n'est pas du texte UTF-8"))),
    }
}

/// `ERRE 'message'` or `ERRE number`: every word and number given goes into the
/// message. `ERRE 0` is error number zero, that is none: the program goes on.
pub fn raise(_: &mut Interp, args: &mut Args) -> Out {
    if matches!(args.items.as_slice(), [Item { value: Value::Int(0), .. }]) {
        args.pop();
        return Ok(Vec::new());
    }
    let parts: Vec<String> = args
        .take_all()
        .iter()
        .map(|item| match &item.value {
            Value::Word(w) => Ok(w.trim_end().to_owned()),
            Value::Int(n) => Ok(n.to_string()),
            Value::Real(v) => Ok(default_real(v.value())),
            _ => Err(Error::operand(format!("ERRE refuse {}", item.describe()))),
        })
        .collect::<Result<_>>()?;
    let message = match parts.as_slice() {
        [] => return Err(args.missing("MOT ou ENTIER")),
        [only] if only.parse::<i64>().is_ok() => format!("erreur numero {only}"),
        _ => parts.join(" "),
    };
    Err(Error::new(ErrorKind::User, message))
}

/// Six values per line.
fn columns(values: impl Iterator<Item = String>) -> Vec<String> {
    let all: Vec<String> = values.map(|v| format!("{v:>13}")).collect();
    all.chunks(6).map(|row| format!("  {}", row.join(" "))).collect()
}

fn key_text(it: &Interp, key: &Key) -> String {
    match key {
        Key::Int(v) => v.to_string(),
        Key::Real(v) => scientific(*v, 5),
        Key::Word(w) => w.clone(),
        Key::Bool(b) => logical(*b).into(),
        Key::Point(p) => format!("POINT {}", it.nodes.number(*p)),
    }
}

pub fn list(it: &mut Interp, args: &mut Args) -> Out {
    let summary = args.keyword(&["RESU"]).is_some();
    let item = args.pop().ok_or_else(|| args.missing("objet a lister"))?;
    let mut lines = vec![format!(" {}", item.value.type_name())];
    let head = &mut lines[0];
    match &item.value {
        Value::Null => {}
        Value::Configur(o) => {
            let file = |name: &str, path: &Option<String>| path.as_ref().map(|p| format!("  {name} : {p}"));
            lines.push(format!(
                "  DIME {} ELEM {} MODE {} ECHO {}",
                o.dim,
                o.elem.map_or("-", ElemKind::name),
                o.space.name(),
                o.echo
            ));
            lines.push(format!("  DENS {} COUL {}", default_real(o.density), o.color));
            lines.extend(
                [
                    file("SORT", &o.sort_file),
                    o.sort_format.map(|f| format!("  SORT format : {}", f.name())),
                    file("SAUV", &o.save_file),
                    file("REST", &o.restore_file),
                    file("ACQU", &o.acqu_file),
                    file("LECT", &o.lect_file),
                    o.plot_device.map(|d| format!("  TRAC : {}", d.name())),
                    file("FTRA", &o.plot_file),
                ]
                .into_iter()
                .flatten(),
            );
        }
        Value::Positions(places) => head.push_str(&format!(" : coordonnees de {} noeud(s)", places.len())),
        Value::Int(v) => head.push_str(&format!(" valant : {v}")),
        Value::Real(v) => head.push_str(&format!(" valant : {}", default_real(v.value()))),
        Value::Word(v) => head.push_str(&format!(" valant : {v}")),
        Value::Bool(v) => head.push_str(&format!(" valant : {}", logical(*v))),
        Value::Point(p) => {
            let xyz = it.nodes.xyz(*p);
            let xyz: Vec<String> = xyz[..it.options.dim.max(1)].iter().map(|c| default_real(*c)).collect();
            head.push_str(&format!(
                " numero {} : {} densite {}",
                it.nodes.number(*p),
                xyz.join(" "),
                default_real(it.nodes.density(*p))
            ));
        }
        Value::Reals(v) => {
            head.push_str(&format!(" de {} valeur(s)", v.len()));
            lines.extend(columns(v.iter().map(|x| default_real(*x))));
        }
        Value::Ints(v) => {
            head.push_str(&format!(" de {} valeur(s)", v.len()));
            lines.extend(columns(v.iter().map(i64::to_string)));
        }
        Value::Words(v) => {
            head.push_str(&format!(" de {} mot(s)", v.len()));
            lines.extend(columns(v.iter().cloned()));
        }
        Value::Mesh(m) => {
            head.push_str(&format!(" de {} element(s) et {} noeud(s)", m.element_count(), m.nodes().len()));
            for z in &m.zones {
                lines.push(format!("  {} {} : {} element(s)", z.kind.name(), z.color, z.len()));
                if !summary {
                    lines.extend(z.elements().map(|e| {
                        let ids: Vec<String> = e.iter().map(|&n| it.nodes.number(n).to_string()).collect();
                        format!("   {}", ids.join(" "))
                    }));
                }
            }
        }
        Value::NodeField(f) => {
            head.push_str(&format!(" nature {} : {} point(s)", f.nature.name(), f.nodes().len()));
            for (name, values) in &f.comps {
                lines.push(format!("  composante {name}"));
                if !summary {
                    let line = |(n, v): (&usize, &f64)| {
                        format!("   {:>8} {}", it.nodes.number(*n), default_real(*v))
                    };
                    lines.extend(values.iter().map(line));
                }
            }
        }
        Value::NodeFields(list) => {
            head.push_str(&format!(" : {} champ(s)", list.len()));
            for (i, f) in list.iter().enumerate() {
                let names: Vec<&str> = f.comps.iter().map(|c| c.0.as_str()).collect();
                lines.push(format!("  {:>6} : {} point(s), {}", i + 1, f.nodes().len(), names.join(" ")));
            }
        }
        Value::ElemField(f) => {
            head.push_str(&format!(" {} : {} zone(s)", f.subtype, f.zones.len()));
            for z in &f.zones {
                lines.push(format!(
                    "  {} : {} element(s), {} point(s) par element",
                    z.support.kind.name(),
                    z.support.len(),
                    z.per_elem
                ));
                for (name, values) in &z.comps {
                    lines.push(format!("  composante {name}"));
                    if !summary {
                        lines.extend(columns(values.iter().map(|v| default_real(*v))));
                    }
                }
            }
        }
        Value::Model(m) => {
            for z in &m.zones {
                let pole = z.space.pole().map(|n| format!(" support POINT {}", it.nodes.number(n)));
                lines.push(format!(
                    "  {} {}{} {}{} : {} element(s)",
                    z.support.kind.name(),
                    z.physics.name(),
                    if z.mean_dilatation { " BBAR" } else { "" },
                    z.space.name(),
                    pole.unwrap_or_default(),
                    z.support.len()
                ));
            }
        }
        Value::Stiffness(k) => {
            for e in k.elements() {
                let names: Vec<&str> = e
                    .dofs
                    .iter()
                    .filter(|d| d.0 == 0 || d.0 == e.support.kind.nodes())
                    .map(|d| d.1)
                    .collect();
                lines.push(format!(
                    "  {} : {} matrice(s), inconnues {}",
                    e.support.kind.name(),
                    e.support.len(),
                    names.join(" ")
                ));
            }
            lines.push(format!("  {} condition(s) imposee(s)", k.constraints().count()));
        }
        Value::Table(t) => {
            for (key, value) in t.borrow().iter() {
                lines.push(format!("  {} : {}", key_text(it, key), Item::computed(value.clone()).describe()));
            }
        }
        Value::Evolution(e) => {
            for c in &e.curves {
                lines.push(format!("  courbe {} / {}", c.x_name, c.y_name));
                if !summary {
                    let pairs = c.x.iter().zip(&c.y);
                    lines.extend(
                        pairs.map(|(x, y)| format!("  {:>13} {:>13}", default_real(*x), default_real(*y))),
                    );
                }
            }
        }
        Value::Procedure(p) => head.push_str(&format!(" {}", p.name)),
        Value::Loading(loads) => {
            for load in loads.iter() {
                let libre = if load.libre { " LIBRE" } else { "" };
                lines.push(format!(
                    "  chargement {} : {} point(s){libre}",
                    load.name,
                    load.field.nodes().len()
                ));
            }
        }
        Value::Deformed(shapes) => head.push_str(&format!(" de {} maillage(s)", shapes.len())),
        Value::Vectors(arrows) => head.push_str(&format!(" de {} champ(s)", arrows.len())),
        Value::Cloud(columns) => {
            for (name, value) in columns.iter() {
                lines.push(format!("  {name} : {}", value.type_name()));
            }
        }
    }
    for line in lines {
        it.print(&line);
    }
    Ok(Vec::new())
}

//! Statement execution, name lookup and procedure calls.

use crate::args::{Args, Item, Origin, number};
use crate::ops;
use gibiane_core::ast::{Expr, Param, Procedure, Stmt, StmtKind, Target};
use gibiane_core::{Error, ErrorKind, Key, NodeId, NodeStore, Options, Result, Table, Value};
use gibiane_parser::Parser;
use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

const MAX_CALL_DEPTH: usize = 1000;

#[derive(Default)]
struct Scope {
    vars: HashMap<String, Value>,
    /// Arguments of the running procedure not yet read by ARGU.
    args: Args,
    /// Results given by RESP.
    responses: Vec<Value>,
}

/// The last call an instruction made itself, not inside parentheses.
struct Call {
    id: u64,
    callee: Callable,
    results: usize,
}

/// What an instruction leaves once every operator in it has run.
#[derive(Default)]
struct Evaluated {
    items: Vec<Item>,
    last: Option<Call>,
    /// Something other than `+`, `EGA`... ran, so the operator was found.
    named_operator: bool,
}

impl Evaluated {
    /// The first item, past the `named` ones, that would be lost. Only the
    /// surplus results of one call may go unnamed.
    fn dropped(&self, named: usize) -> Option<&Item> {
        let call = match (named.checked_sub(1), &self.last) {
            (Some(last_named), _) => self.items.get(last_named).map(|i| i.origin),
            (None, Some(call)) => Some(Origin::Result(call.id)),
            (None, None) => self.items.first().map(|i| i.origin),
        };
        let surplus = |i: &Item| matches!(i.origin, Origin::Result(_)) && Some(i.origin) == call;
        self.items.get(named..)?.iter().find(|i| !surplus(i))
    }

    /// The word standing where the operator should: anywhere if nothing ran,
    /// in front if only infix operators did.
    fn unknown_operator(&self) -> Option<&Item> {
        let bare = |i: &&Item| matches!(i.origin, Origin::Source | Origin::Unset) && i.as_word().is_some();
        match self.last {
            None => self.items.iter().find(bare),
            Some(_) if !self.named_operator => self.items.first().filter(bare),
            Some(_) => None,
        }
    }

    fn refuse(&self, dropped: &Item) -> Error {
        match self.unknown_operator() {
            Some(word) => Error::new(
                ErrorKind::UndefinedOperator,
                format!("ni operateur ni procedure de ce nom : {}", word.describe()),
            ),
            None => Error::operand(format!("operande en trop : {}", dropped.describe())),
        }
    }
}

/// How a statement hands over to what follows it.
enum Flow {
    Next,
    Quit(String),
    Iterate(String),
    /// `FIN ;`, possibly deep inside procedures.
    Stop,
}

pub struct Interp<'a> {
    pub nodes: NodeStore,
    pub options: Options,
    pub title: String,
    pub statements: u64,
    /// Statements, loop turns and procedure calls still allowed.
    steps_left: u64,
    max_steps: u64,
    pub warnings: Vec<String>,
    pub finished: bool,
    /// Terms already drawn from the random generator of `BRUI`.
    pub drawn: u64,
    /// What `TEMPS` measures.
    pub timers: ops::Timers,
    /// Calls made so far, to tell their results apart.
    calls: u64,
    /// What `ACQU` has not yet read of the file of `OPTI ACQU`.
    pub input: Option<ops::Input>,
    scopes: Vec<Scope>,
    out: &'a mut dyn FnMut(&str),
}

impl<'a> Interp<'a> {
    pub fn new(max_steps: u64, out: &'a mut dyn FnMut(&str)) -> Self {
        let mut global = Scope::default();
        for (name, value) in [
            ("PI", Value::real(std::f64::consts::PI)),
            ("VRAI", Value::Bool(true)),
            ("FAUX", Value::Bool(false)),
        ] {
            global.vars.insert(name.into(), value);
        }
        Self {
            nodes: NodeStore::default(),
            options: Options::default(),
            title: String::new(),
            statements: 0,
            steps_left: max_steps,
            max_steps,
            warnings: Vec::new(),
            finished: false,
            drawn: 0,
            timers: ops::Timers::new(),
            calls: 0,
            input: None,
            scopes: vec![global],
            out,
        }
    }

    pub fn print(&mut self, line: &str) {
        (self.out)(line);
    }

    pub fn warn(&mut self, message: impl Into<String>) {
        let message = message.into();
        if !self.warnings.contains(&message) {
            self.warnings.push(message);
        }
    }

    pub fn globals(&self) -> impl Iterator<Item = (&String, &Value)> {
        self.scopes[0].vars.iter()
    }

    pub fn run(&mut self, source: &str) -> Result<()> {
        let mut parser = Parser::new(source);
        let mut echoed = 0;
        while let Some((stmt, last_line)) = parser.next_statement()? {
            if self.options.echo > 0 {
                for n in echoed + 1..=last_line {
                    let text = parser.source_line(n).unwrap_or_default();
                    self.print(&format!(" $ {text}"));
                }
            }
            echoed = echoed.max(last_line);
            match self.exec(&stmt)? {
                Flow::Next => {}
                Flow::Stop => {
                    self.finished = true;
                    return Ok(());
                }
                Flow::Quit(name) | Flow::Iterate(name) => {
                    return Err(Error::new(ErrorKind::Syntax, format!("{name} n'est pas un bloc en cours"))
                        .at_line(stmt.line));
                }
            }
        }
        Ok(())
    }

    fn exec_block(&mut self, body: &[Stmt]) -> Result<Flow> {
        for stmt in body {
            match self.exec(stmt)? {
                Flow::Next => {}
                other => return Ok(other),
            }
        }
        Ok(Flow::Next)
    }

    /// Stops programs that would never end, such as `REPE B ; FIN B ;`.
    fn step(&mut self) -> Result<()> {
        self.steps_left = self.steps_left.checked_sub(1).ok_or_else(|| {
            Error::value(format!(
                "limite de {} pas d'execution atteinte : boucle sans fin ? Sinon augmenter --max-steps",
                self.max_steps
            ))
        })?;
        Ok(())
    }

    fn exec(&mut self, stmt: &Stmt) -> Result<Flow> {
        self.step().map_err(|e| e.at_line(stmt.line))?;
        self.statements += 1;
        self.exec_kind(&stmt.kind).map_err(|e| e.at_line(stmt.line))
    }

    fn exec_kind(&mut self, kind: &StmtKind) -> Result<Flow> {
        match kind {
            StmtKind::Assign(targets, phrase) => {
                let values = self.assigned_values(targets, phrase)?;
                if !self.finished {
                    for (target, value) in targets.iter().zip(values) {
                        self.assign(target, value)?;
                    }
                }
            }
            StmtKind::Exec(phrase) => self.exec_phrase(phrase)?,
            StmtKind::If { condition, then, otherwise } => {
                let items = self.eval(condition)?;
                return match items.as_slice() {
                    _ if self.finished => Ok(Flow::Stop),
                    [Item { value: Value::Bool(b), .. }] => {
                        self.exec_block(if *b { then } else { otherwise })
                    }
                    _ => Err(expected("LOGIQUE", &items).in_operator("SI")),
                };
            }
            StmtKind::Loop { name, count, body } => return self.exec_loop(name, count, body),
            StmtKind::Quit(name) => return Ok(Flow::Quit(name.clone())),
            StmtKind::Iterate(name) => return Ok(Flow::Iterate(name.clone())),
            StmtKind::Define(p) => self.set(&p.name, Value::Procedure(p.clone())),
            StmtKind::Arguments(params) => {
                if self.scopes.len() == 1 {
                    return Err(Error::new(ErrorKind::Syntax, "ARGU hors d'une procedure"));
                }
                self.bind(params)?;
            }
            StmtKind::Respond(items) => {
                if self.scopes.len() == 1 {
                    return Err(Error::new(ErrorKind::Syntax, "RESP hors d'une procedure"));
                }
                let values = self.values(items)?;
                self.scope().responses.extend(values);
            }
            StmtKind::Stop => return Ok(Flow::Stop),
        }
        Ok(if self.finished { Flow::Stop } else { Flow::Next })
    }

    fn exec_loop(&mut self, name: &str, count: &[Expr], body: &[Stmt]) -> Result<Flow> {
        let limit = if count.is_empty() {
            None
        } else {
            let items = self.eval(count)?;
            match items.as_slice() {
                [Item { value: Value::Int(n), .. }] => (*n > 0).then_some(*n),
                _ => return Err(expected("ENTIER", &items).in_operator("REPETER")),
            }
        };
        let counter = format!("&{name}");
        let mut turn = 0;
        while limit.is_none_or(|n| turn < n) {
            self.step().map_err(|e| e.in_operator("REPETER"))?;
            turn += 1;
            self.set(&counter, Value::Int(turn));
            match self.exec_block(body)? {
                Flow::Quit(n) if n == name => break,
                Flow::Iterate(n) if n == name => {}
                Flow::Next => {}
                other => return Ok(other),
            }
        }
        Ok(Flow::Next)
    }

    fn exec_phrase(&mut self, phrase: &[Expr]) -> Result<()> {
        if let [Expr::Name(op), rest @ ..] = phrase
            && op.starts_with("OUBL")
            && self.lookup(op).is_none()
        {
            return self.forget(rest);
        }
        // `SAUV` needs the names of its operands, not only their values.
        if let [Expr::Name(op) | Expr::Str(op), rest @ ..] = phrase
            && (op.starts_with("SAUV") || op.starts_with("REST"))
            && !matches!(self.lookup(op), Some(Value::Procedure(_)))
        {
            return if op.starts_with("SAUV") {
                ops::save(self, rest).map_err(|e| e.in_operator("SAUV"))
            } else {
                ops::restore(self, rest).map_err(|e| e.in_operator("REST"))
            };
        }
        // `ACQU name*TYPE ...` binds names, so it reads the words as written.
        if let [Expr::Name(op) | Expr::Str(op), rest @ ..] = phrase
            && op.starts_with("ACQU")
            && !matches!(self.lookup(op), Some(Value::Procedure(_)))
        {
            return ops::acquire(self, rest).map_err(|e| e.in_operator("ACQU"));
        }
        let left = self.evaluate(phrase)?;
        match left.dropped(0) {
            None => Ok(()),
            // Numbers alone: the instruction names no operator at all.
            Some(first)
                if left.last.is_none()
                    && left.unknown_operator().is_none()
                    && first.origin == Origin::Source =>
            {
                Err(Error::new(
                    ErrorKind::UndefinedOperator,
                    format!("aucun operateur ni procedure dans l'instruction : {}", first.describe()),
                ))
            }
            Some(first) => Err(left.refuse(first)),
        }
    }

    /// `OUBL NAME ;` or `OUBL TAB KEY ;`
    fn forget(&mut self, operands: &[Expr]) -> Result<()> {
        match operands {
            [Expr::Name(name)] => {
                self.set(name, Value::Null);
                Ok(())
            }
            [table, key] => {
                let (table, key) = (self.eval_one(table)?, self.eval_one(key)?);
                let Value::Table(t) = table.value else {
                    return Err(Error::operand("OUBL attend une TABLE et un indice"));
                };
                t.borrow_mut().remove(&Key::try_from(&key.value)?);
                Ok(())
            }
            _ => Err(Error::operand("OUBL attend un nom, ou une TABLE et un indice")),
        }
        .map_err(|e| e.in_operator("OUBL"))
    }

    fn assigned_values(&mut self, targets: &[Target], phrase: &[Expr]) -> Result<Vec<Value>> {
        // A lone variable or table entry is a value, even if it holds an
        // operator name. A quoted name is the operator itself: storing it takes
        // `MOT 'NAME'`.
        let lone = match phrase {
            [single @ Expr::Index(..)] => Some(self.eval_one(single)?.value),
            [Expr::Name(name)] => self.lookup(name).filter(|v| matches!(v, Value::Word(_))).cloned(),
            _ => None,
        };
        if let Some(value) = lone {
            return if targets.len() == 1 { Ok(vec![value]) } else { Err(too_few(1, targets.len())) };
        }
        let mut left = self.evaluate(phrase)?;
        if self.finished {
            return Ok(Vec::new());
        }
        if let Some(call) = left.last.as_ref().filter(|c| c.results == 0) {
            return Err(Error::operand("aucun resultat a affecter").in_operator(call.callee.name()));
        }
        if targets.len() == 1
            && let Some(point) = self.as_point(&left.items)?
        {
            return Ok(vec![point]);
        }
        if left.items.len() < targets.len() {
            return Err(too_few(left.items.len(), targets.len()));
        }
        if let Some(item) = left.dropped(targets.len()) {
            return Err(left.refuse(item));
        }
        left.items.truncate(targets.len());
        if let Some(symbol) = left.items.iter().find(|i| i.origin == Origin::Symbol) {
            return Err(unexpected(symbol));
        }
        Ok(left.items.into_iter().map(|i| i.value).collect())
    }

    fn assign(&mut self, target: &Target, value: Value) -> Result<()> {
        let value = match &target.ty {
            None => value,
            Some(ty) => value.coerce(ty).ok_or_else(|| {
                Error::operand(format!("{} doit etre de type {ty}, pas {}", target.name, value.type_name()))
            })?,
        };
        let Some((last, path)) = target.path.split_last() else {
            self.set(&target.name, value);
            return Ok(());
        };
        let mut holder = self.lookup(&target.name).cloned();
        for key in path {
            holder = match holder {
                Some(Value::Table(t)) => {
                    let key = Key::try_from(&self.eval_one(key)?.value)?;
                    t.borrow().get(&key).cloned()
                }
                _ => None,
            };
        }
        let Some(Value::Table(table)) = holder else {
            return Err(Error::operand(format!(
                "{} n'est pas une TABLE : l'initialiser avec TABLE",
                target.name
            )));
        };
        let key = Key::try_from(&self.eval_one(last)?.value)?;
        table.borrow_mut().insert(key, value);
        Ok(())
    }

    fn scope(&mut self) -> &mut Scope {
        self.scopes.last_mut().expect("the global scope is never removed")
    }

    /// Every variable visible from here, the innermost definition first.
    pub fn visible_names(&self) -> std::collections::BTreeSet<String> {
        self.scopes.iter().flat_map(|s| s.vars.keys().cloned()).collect()
    }

    /// Every node that a variable, or an operand or a result of a procedure under
    /// way, holds.
    pub(crate) fn visit_nodes(&self, see: &mut impl FnMut(NodeId)) {
        let mut tables = Vec::new();
        self.options.space.pole().into_iter().for_each(&mut *see);
        for scope in &self.scopes {
            let operands = scope.args.items.iter().map(|i| &i.value);
            for value in scope.vars.values().chain(operands).chain(&scope.responses) {
                value.visit_nodes(&mut tables, see);
            }
        }
    }

    pub(crate) fn set(&mut self, name: &str, value: Value) {
        self.scope().vars.insert(name.to_owned(), value);
    }

    /// Procedures see the objects of their callers but cannot rebind them. A
    /// name starting with `!` is private to its procedure.
    pub fn lookup(&self, name: &str) -> Option<&Value> {
        let visible = if name.starts_with('!') { 1 } else { self.scopes.len() };
        self.scopes.iter().rev().take(visible).find_map(|s| s.vars.get(name))
    }

    /// Evaluates an instruction from left to right, without precedence: the
    /// leftmost operator runs first and its result replaces it. An operand left
    /// by a last call without result is not the value of the instruction.
    pub fn eval(&mut self, exprs: &[Expr]) -> Result<Vec<Item>> {
        let left = self.evaluate(exprs)?;
        if let (Some(call), Some(item)) = (&left.last, left.items.first())
            && call.results == 0
        {
            return Err(left.refuse(item).in_operator(call.callee.name()));
        }
        Ok(left.items)
    }

    fn evaluate(&mut self, exprs: &[Expr]) -> Result<Evaluated> {
        let mut items = Vec::with_capacity(exprs.len());
        for e in exprs {
            if let Expr::Group(inner) = e {
                items.extend(self.eval_group(inner)?);
            } else {
                items.push(self.eval_one(e)?);
            }
            if self.finished {
                return Ok(Evaluated::default());
            }
        }
        let mut last = None;
        let mut named_operator = false;
        loop {
            let found = items.iter().enumerate().find_map(|(i, item)| self.callable(item).map(|c| (i, c)));
            let Some((at, callable)) = found else {
                return Ok(Evaluated { items, last, named_operator });
            };
            if self.nodes.has_merged() {
                for item in &mut items {
                    item.value = item.value.canonical(&self.nodes)?;
                }
            }
            let called = items.remove(at);
            let mut args = Args { items, split: at };
            let results = match &callable {
                Callable::Builtin(op) => {
                    let start = std::time::Instant::now();
                    let results = (op.run)(self, &mut args).map_err(|e| {
                        let missing = op.name == ops::UNAVAILABLE.name;
                        let written = called.as_word().filter(|_| missing);
                        e.in_operator(written.unwrap_or(op.name))
                    })?;
                    self.timers.record(op.name, start.elapsed());
                    results
                }
                Callable::Procedure(p) => self.call(p, &mut args)?,
            };
            if self.finished {
                return Ok(Evaluated::default());
            }
            self.calls += 1;
            let id = self.calls;
            let infix = matches!(callable, Callable::Builtin(op) if op.infix);
            last = Some(Call { id, callee: callable, results: results.len() });
            named_operator |= !infix;
            // Infix operators leave their result where they stood.
            let position = if infix { args.split } else { 0 };
            items = args.items;
            let results = results.into_iter().map(|value| Item { value, origin: Origin::Result(id) });
            items.splice(position..position, results);
        }
    }

    fn eval_group(&mut self, inner: &[Expr]) -> Result<Vec<Item>> {
        let items = self.eval(inner)?;
        if let Some(point) = self.as_point(&items)? {
            // The results of one call remain its result once grouped.
            let origin = match items[0].origin {
                call @ Origin::Result(_) if items.iter().all(|i| i.origin == call) => call,
                _ => Origin::Computed,
            };
            return Ok(vec![Item { value: point, origin }]);
        }
        Ok(items
            .into_iter()
            .map(|i| Item {
                origin: if i.origin == Origin::Source { Origin::Computed } else { i.origin },
                ..i
            })
            .collect())
    }

    /// Two or three numbers in a row are the coordinates of a new point.
    fn as_point(&mut self, items: &[Item]) -> Result<Option<Value>> {
        let Some(coords) = items.iter().map(number).collect::<Option<Vec<f64>>>() else {
            return Ok(None);
        };
        if coords.len() < 2 {
            return Ok(None);
        }
        self.new_point(&coords).map(Some)
    }

    pub fn new_point(&mut self, coords: &[f64]) -> Result<Value> {
        if self.options.dim == 0 {
            return Err(Error::operand("donner OPTI DIME avant de creer un point"));
        }
        if coords.len() != self.options.dim {
            return Err(Error::operand(format!(
                "{} coordonnee(s) donnee(s) en dimension {}",
                coords.len(),
                self.options.dim
            )));
        }
        let mut xyz = [0.0; 3];
        xyz[..coords.len()].copy_from_slice(coords);
        Ok(Value::Point(self.nodes.add(xyz, self.options.density)?))
    }

    pub(crate) fn callable(&self, item: &Item) -> Option<Callable> {
        if matches!(item.origin, Origin::Computed | Origin::Result(_)) {
            return None;
        }
        match &item.value {
            Value::Procedure(p) => Some(Callable::Procedure(p.clone())),
            Value::Word(w) => {
                if let Some(Value::Procedure(p)) = self.lookup(w) {
                    return Some(Callable::Procedure(p.clone()));
                }
                ops::find(w).map(Callable::Builtin)
            }
            _ => None,
        }
    }

    /// One item that is not a parenthesised instruction, or a parenthesised one
    /// with a single result.
    fn eval_one(&mut self, e: &Expr) -> Result<Item> {
        let source = |value| Ok(Item { value, origin: Origin::Source });
        match e {
            Expr::Int(v) => source(Value::Int(*v)),
            Expr::Real(v) => source(Value::Real(*v)),
            Expr::Str(v) => source(Value::word(v)),
            Expr::Symbol(s) => Ok(Item { value: Value::word(s), origin: Origin::Symbol }),
            Expr::Name(name) => match self.lookup(name) {
                Some(value) => source(value.clone()),
                None => Ok(Item { value: Value::word(name), origin: Origin::Unset }),
            },
            Expr::Group(inner) => {
                let mut items = self.eval_group(inner)?;
                match (items.pop(), items.is_empty()) {
                    (Some(item), true) => Ok(item),
                    _ => Err(Error::operand("une seule valeur est attendue entre parentheses")),
                }
            }
            Expr::Index(table, key) => {
                let holder = self.eval_one(table)?;
                let key = self.eval_one(key)?;
                let Value::Table(t) = &holder.value else {
                    return Err(Error::operand(format!("on ne peut pas indicer : {}", holder.describe())));
                };
                let found = t.borrow().get(&Key::try_from(&key.value)?).cloned();
                match found {
                    Some(value) => source(value),
                    None => Err(Error::value(format!("indice absent de la TABLE : {}", key.describe()))),
                }
            }
        }
    }

    /// Each expression as a value of its own, for RESP and FINP.
    fn values(&mut self, exprs: &[Expr]) -> Result<Vec<Value>> {
        exprs
            .iter()
            .map(|e| match self.eval_one(e)? {
                symbol if symbol.origin == Origin::Symbol => Err(unexpected(&symbol)),
                item => Ok(item.value),
            })
            .collect()
    }

    /// Reads declared arguments from those left in the current call.
    fn bind(&mut self, params: &[Param]) -> Result<()> {
        for p in params {
            let args = &mut self.scope().args;
            let found = match &p.ty {
                None => args.pop().map(|i| i.value),
                Some(ty) => {
                    let ty = canonical_type(ty);
                    args.items
                        .iter()
                        .position(|i| i.origin != Origin::Symbol && i.value.coerce(ty).is_some())
                        .and_then(|at| args.remove(at).value.coerce(ty))
                }
            };
            let value = match found {
                Some(v) => v,
                None if !p.required => Value::Null,
                None => {
                    let wanted = p.ty.as_deref().map_or("quelconque", canonical_type);
                    let e = args.missing(wanted);
                    return Err(Error::operand(format!("argument {} : {}", p.name, e.message)));
                }
            };
            self.set(&p.name, value);
        }
        Ok(())
    }

    pub(crate) fn call(&mut self, p: &Rc<Procedure>, args: &mut Args) -> Result<Vec<Value>> {
        if self.scopes.len() > MAX_CALL_DEPTH {
            return Err(Error::value("trop d'appels de procedures imbriques").in_operator(&p.name));
        }
        self.step().map_err(|e| e.in_operator(&p.name))?;
        self.scopes.push(Scope { args: std::mem::take(args), ..Scope::default() });
        let result = self.call_in_scope(p);
        if let Some(scope) = self.scopes.pop() {
            *args = scope.args;
        }
        result.map_err(|e| e.in_operator(&p.name))
    }

    fn call_in_scope(&mut self, p: &Rc<Procedure>) -> Result<Vec<Value>> {
        self.bind(&p.params)?;
        match self.exec_block(&p.body)? {
            Flow::Next => {}
            Flow::Quit(name) if name == p.name => {}
            Flow::Quit(name) | Flow::Iterate(name) => {
                return Err(Error::new(
                    ErrorKind::Syntax,
                    format!("{name} n'est ni un bloc en cours ni cette procedure"),
                ));
            }
            Flow::Stop => {
                self.finished = true;
                return Ok(Vec::new());
            }
        }
        let mut out = std::mem::take(&mut self.scope().responses);
        out.extend(self.values(&p.results).map_err(|e| e.at_line(p.results_line))?);
        Ok(out)
    }

    pub fn new_table() -> Value {
        Value::Table(Rc::new(RefCell::new(Table::new())))
    }
}

pub(crate) enum Callable {
    Builtin(&'static ops::Operator),
    Procedure(Rc<Procedure>),
}

impl Callable {
    fn name(&self) -> &str {
        match self {
            Self::Builtin(op) => op.name,
            Self::Procedure(p) => &p.name,
        }
    }
}

/// Full type name from its first four letters (`FLOT`, `MODELE`...).
fn canonical_type(name: &str) -> &'static str {
    const TYPES: [&str; 22] = [
        "ENTIER", "FLOTTANT", "MOT", "LOGIQUE", "POINT", "MAILLAGE", "LISTREEL", "LISTENTI", "LISTMOTS",
        "CHPOINT", "MCHAML", "MMODEL", "RIGIDITE", "TABLE", "EVOLUTIO", "PROCEDUR", "ANNULE", "CHARGEME",
        "DEFORME", "VECTEUR", "NUAGE", "CONFIGUR",
    ];
    let name = name.trim_end();
    if let Some(exact) = TYPES.iter().find(|t| **t == name) {
        return exact;
    }
    // LISTREEL, LISTENTI and LISTMOTS only differ after four letters.
    let same = |t: &&&str| !t.starts_with("LIST") && t.get(..4).is_some_and(|p| name.starts_with(p));
    TYPES.iter().find(same).copied().unwrap_or("INCONNU")
}

fn unexpected(symbol: &Item) -> Error {
    Error::operand(format!("operande inattendu : {}", symbol.describe()))
}

fn too_few(results: usize, names: usize) -> Error {
    Error::operand(format!("{results} resultat(s) pour {names} nom(s) a gauche de ="))
}

fn expected(wanted: &str, items: &[Item]) -> Error {
    Args { items: items.to_vec(), split: 0 }.missing(wanted)
}

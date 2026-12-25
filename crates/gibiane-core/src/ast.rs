//! Syntax tree. Gibiane has no operator precedence, so an instruction stays a
//! flat list of items until it is evaluated from left to right.

use crate::Real;
use std::rc::Rc;

#[derive(Clone, Debug, PartialEq)]
pub enum Expr {
    Int(i64),
    Real(Real),
    /// Quoted text.
    Str(String),
    /// Upper-cased name: a variable, an operator or a keyword.
    Name(String),
    /// `+ - * / ** < > <EG >EG`.
    Symbol(&'static str),
    /// Parenthesised instruction.
    Group(Vec<Expr>),
    /// `table . key`.
    Index(Box<Expr>, Box<Expr>),
}

#[derive(Clone, Debug, PartialEq)]
pub struct Target {
    pub name: String,
    pub path: Vec<Expr>,
    /// `K*ENTIER = ...`
    pub ty: Option<String>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Param {
    pub name: String,
    pub ty: Option<String>,
    pub required: bool,
}

#[derive(Debug, PartialEq)]
pub struct Procedure {
    pub name: String,
    pub params: Vec<Param>,
    pub body: Vec<Stmt>,
    pub results: Vec<Expr>,
    pub results_line: usize,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Stmt {
    pub line: usize,
    pub kind: StmtKind,
}

#[derive(Clone, Debug, PartialEq)]
pub enum StmtKind {
    Assign(Vec<Target>, Vec<Expr>),
    Exec(Vec<Expr>),
    If {
        condition: Vec<Expr>,
        then: Vec<Stmt>,
        otherwise: Vec<Stmt>,
    },
    Loop {
        name: String,
        count: Vec<Expr>,
        body: Vec<Stmt>,
    },
    Quit(String),
    Iterate(String),
    Define(Rc<Procedure>),
    Arguments(Vec<Param>),
    Respond(Vec<Expr>),
    /// `FIN ;`
    Stop,
}

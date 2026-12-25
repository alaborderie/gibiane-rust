//! Tree-walking evaluator and operator library.

mod args;
mod eval;
pub mod med;
mod ops;

use eval::Interp;
use gibiane_core::{Error, ErrorKind, Value};
pub use gibiane_parser::decode;

/// Room for deeply recursive Gibiane procedures. Pages are only committed when
/// touched.
const STACK_BYTES: usize = 1 << 29;

/// Statements, loop turns and procedure calls a run may take by default: a few
/// seconds of pure looping.
pub const DEFAULT_MAX_STEPS: u64 = 10_000_000;

/// Scalar global variable left at the end of a run.
#[derive(Clone, Debug, PartialEq)]
pub enum Scalar {
    Int(i64),
    Real(f64),
    Bool(bool),
    Word(String),
}

/// What a run did, independent of what it printed.
#[derive(Clone, Debug, Default)]
pub struct Report {
    pub error: Option<Error>,
    pub statements: u64,
    pub nodes: usize,
    /// `FIN ;` was reached.
    pub finished: bool,
    pub warnings: Vec<String>,
    pub scalars: Vec<(String, Scalar)>,
}

/// Runs a program and hands every output line to `print`. The error that ends
/// the run, if any, is in the report and is not printed.
pub fn run(source: &str, print: impl FnMut(&str) + Send) -> Report {
    run_with_limit(source, DEFAULT_MAX_STEPS, print)
}

/// Like [`run`], but stops with an error after `max_steps` steps.
pub fn run_with_limit(source: &str, max_steps: u64, print: impl FnMut(&str) + Send) -> Report {
    std::thread::scope(|scope| {
        let worker = std::thread::Builder::new()
            .stack_size(STACK_BYTES)
            .spawn_scoped(scope, move || run_here(source, max_steps, print));
        let result = match worker {
            Ok(handle) => handle.join().map_err(|_| "erreur interne de l'interpreteur".to_owned()),
            Err(e) => Err(format!("impossible de demarrer l'interpreteur : {e}")),
        };
        result.unwrap_or_else(|message| Report {
            error: Some(Error::new(ErrorKind::Unsupported, message)),
            ..Report::default()
        })
    })
}

fn run_here(source: &str, max_steps: u64, mut print: impl FnMut(&str)) -> Report {
    let mut interp = Interp::new(max_steps, &mut print);
    let error = interp.run(source).err();
    let mut scalars: Vec<(String, Scalar)> = interp
        .globals()
        .filter_map(|(name, value)| {
            let scalar = match value {
                Value::Int(v) => Scalar::Int(*v),
                Value::Real(v) => Scalar::Real(v.value()),
                Value::Bool(v) => Scalar::Bool(*v),
                Value::Word(v) => Scalar::Word(v.to_string()),
                _ => return None,
            };
            Some((name.clone(), scalar))
        })
        .collect();
    scalars.sort_by(|a, b| a.0.cmp(&b.0));
    Report {
        error,
        statements: interp.statements,
        nodes: interp.nodes.len(),
        finished: interp.finished,
        warnings: std::mem::take(&mut interp.warnings),
        scalars,
    }
}

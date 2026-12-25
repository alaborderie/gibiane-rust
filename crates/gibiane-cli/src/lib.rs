//! The `gibiane` command: runs a Gibiane program and prints its listing.

use gibiane_interp::{DEFAULT_MAX_STEPS, Report, Scalar, run_with_limit};
use std::fmt::Write as _;
use std::io::{BufWriter, Write};
use std::process::ExitCode;

const USAGE: &str = "\
usage: gibiane [run] [--json-summary] [--max-steps N] FILE.dgibi
       gibiane [run] --parse-only FILE.dgibi
       gibiane --version
  --parse-only   check the syntax without running anything
  --max-steps N  stop after N statements, loop turns and calls
                 (default: GIBIANE_MAX_STEPS, or 10000000)";

const MAX_STEPS_VARIABLE: &str = "GIBIANE_MAX_STEPS";

const EXIT_FAILED: u8 = 1;
const EXIT_USAGE: u8 = 2;

/// Runs the command line of this process.
pub fn main() -> ExitCode {
    let mut json = false;
    let mut parse_only = false;
    let mut file = None;
    let mut max_steps = None;
    let mut args = std::env::args_os().skip(1).peekable();
    if args.peek().is_some_and(|a| a == "run") {
        args.next();
    }
    while let Some(arg) = args.next() {
        match arg.to_str() {
            Some("--version" | "-V") => {
                println!("gibiane {}", env!("CARGO_PKG_VERSION"));
                return ExitCode::SUCCESS;
            }
            Some("--help" | "-h") => {
                println!("{USAGE}");
                return ExitCode::SUCCESS;
            }
            Some("--json-summary") => json = true,
            Some("--parse-only") => parse_only = true,
            Some("--max-steps") => match args.next().as_deref().and_then(step_count) {
                Some(n) => max_steps = Some(n),
                None => return usage("--max-steps attend un entier positif"),
            },
            Some(option) if option.starts_with('-') => return usage(&format!("option inconnue : {option}")),
            _ if file.is_none() => file = Some(arg),
            _ => return usage("un seul fichier est attendu"),
        }
    }
    let Some(file) = file else {
        return usage("il manque le fichier a executer");
    };
    let max_steps = match (max_steps, std::env::var_os(MAX_STEPS_VARIABLE)) {
        (Some(n), _) => n,
        (None, None) => DEFAULT_MAX_STEPS,
        (None, Some(text)) => match step_count(&text) {
            Some(n) => n,
            None => return usage(&format!("{MAX_STEPS_VARIABLE} attend un entier positif")),
        },
    };
    let bytes = match std::fs::read(&file) {
        Ok(bytes) => bytes,
        Err(e) => {
            eprintln!("gibiane: {}: {e}", file.display());
            return ExitCode::from(EXIT_USAGE);
        }
    };
    let source = gibiane_interp::decode(&bytes);
    if parse_only {
        return match gibiane_parser::Parser::check(&source) {
            Ok(()) => ExitCode::SUCCESS,
            Err(e) => {
                let _ = writeln!(std::io::stdout(), "{e}");
                ExitCode::from(EXIT_FAILED)
            }
        };
    }
    let mut out = BufWriter::new(std::io::stdout());
    // A closed pipe (`| head`) must not turn into a panic; the run just loses
    // its audience.
    let report = run_with_limit(&source, max_steps, |line| {
        let _ = writeln!(out, "{line}");
    });
    if let Some(e) = &report.error {
        let _ = writeln!(out, "{e}");
    }
    if json {
        let _ = writeln!(out, "{}", summary(&report));
    }
    let written = out.flush();
    for w in &report.warnings {
        eprintln!("gibiane: attention : {w}");
    }
    if report.error.is_some() || written.is_err() { ExitCode::from(EXIT_FAILED) } else { ExitCode::SUCCESS }
}

fn step_count(text: &std::ffi::OsStr) -> Option<u64> {
    text.to_str()?.parse().ok().filter(|n| *n > 0)
}

fn usage(message: &str) -> ExitCode {
    eprintln!("gibiane: {message}\n{USAGE}");
    ExitCode::from(EXIT_USAGE)
}

fn summary(report: &Report) -> String {
    let mut out = String::from("{\"status\":");
    out.push_str(if report.error.is_some() { "\"error\"" } else { "\"ok\"" });
    out.push_str(",\"error\":");
    match &report.error {
        None => out.push_str("null"),
        Some(e) => {
            let _ = write!(
                out,
                "{{\"kind\":{},\"operator\":{},\"line\":{},\"message\":{}}}",
                quote(e.kind.label()),
                e.operator.as_deref().map_or("null".into(), quote),
                e.line.map_or("null".into(), |l| l.to_string()),
                quote(&e.message)
            );
        }
    }
    let _ = write!(
        out,
        ",\"finished\":{},\"statements\":{},\"nodes\":{},\"warnings\":[{}],\"scalars\":{{",
        report.finished,
        report.statements,
        report.nodes,
        report.warnings.iter().map(|w| quote(w)).collect::<Vec<_>>().join(",")
    );
    for (i, (name, value)) in report.scalars.iter().enumerate() {
        if i > 0 {
            out.push(',');
        }
        let value = match value {
            Scalar::Int(v) => v.to_string(),
            Scalar::Real(v) if v.is_finite() => format!("{v:e}"),
            Scalar::Real(_) => "null".into(),
            Scalar::Bool(v) => v.to_string(),
            Scalar::Word(v) => quote(v),
        };
        let _ = write!(out, "{}:{value}", quote(name));
    }
    out.push_str("}}");
    out
}

fn quote(text: &str) -> String {
    let mut out = String::from("\"");
    for c in text.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            c if c.is_control() => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

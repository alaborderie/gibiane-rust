//! Diagnostics printed in the `***** ERREUR` style that Cast3M users grep for.

use std::fmt;

pub type Result<T, E = Error> = std::result::Result<T, E>;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ErrorKind {
    Syntax,
    UndefinedOperator,
    /// Missing, extra or wrongly typed operand.
    Operand,
    /// Well-typed operand with an unacceptable value.
    Value,
    Arithmetic,
    Mesh,
    Model,
    SingularMatrix,
    IncompatibleConstraints,
    /// Valid Gibiane that this engine does not implement.
    Unsupported,
    /// Raised by the user with `ERRE`.
    User,
}

impl ErrorKind {
    pub fn label(self) -> &'static str {
        match self {
            Self::Syntax => "SYNTAXE",
            Self::UndefinedOperator => "OPERATEUR INCONNU",
            Self::Operand => "OPERANDE",
            Self::Value => "VALEUR",
            Self::Arithmetic => "ARITHMETIQUE",
            Self::Mesh => "MAILLAGE",
            Self::Model => "MODELE",
            Self::SingularMatrix => "MATRICE SINGULIERE",
            Self::IncompatibleConstraints => "BLOCAGES INCOMPATIBLES",
            Self::Unsupported => "NON DISPONIBLE",
            Self::User => "UTILISATEUR",
        }
    }
}

#[derive(Clone, Debug)]
pub struct Error {
    pub kind: ErrorKind,
    pub message: String,
    pub operator: Option<String>,
    /// 1-based source line.
    pub line: Option<usize>,
}

impl Error {
    pub fn new(kind: ErrorKind, message: impl Into<String>) -> Self {
        Self { kind, message: message.into(), operator: None, line: None }
    }

    pub fn operand(message: impl Into<String>) -> Self {
        Self::new(ErrorKind::Operand, message)
    }

    pub fn value(message: impl Into<String>) -> Self {
        Self::new(ErrorKind::Value, message)
    }

    pub fn unsupported(message: impl Into<String>) -> Self {
        Self::new(ErrorKind::Unsupported, message)
    }

    /// Records the innermost operator; outer callers do not overwrite it.
    pub fn in_operator(mut self, name: &str) -> Self {
        self.operator.get_or_insert_with(|| name.to_owned());
        self
    }

    /// Records the innermost line; outer callers do not overwrite it.
    pub fn at_line(mut self, line: usize) -> Self {
        self.line.get_or_insert(line);
        self
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, " ***** ERREUR ***** {}", self.kind.label())?;
        if let Some(op) = &self.operator {
            write!(f, " dans l'operateur {op}")?;
        }
        if let Some(line) = self.line {
            write!(f, " (ligne {line})")?;
        }
        write!(f, "\n {}", self.message)
    }
}

impl std::error::Error for Error {}

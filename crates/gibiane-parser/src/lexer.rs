use gibiane_core::{Error, ErrorKind, Real, Result};

#[derive(Clone, Debug, PartialEq)]
pub enum Tok {
    Int(i64),
    Real(Real),
    Str(String),
    Name(String),
    Symbol(&'static str),
    Open,
    Close,
    Equal,
    Dot,
    Semicolon,
    End,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Token {
    pub tok: Tok,
    pub line: usize,
}

pub struct Lexer {
    lines: Vec<Vec<char>>,
    line: usize,
    col: usize,
    /// Previous token, and whether nothing separates it from the cursor.
    previous: Option<Tok>,
    touching: bool,
}

/// `$` is a plain character of names, by convention that of models (`$DOM`).
fn is_name_start(c: char) -> bool {
    c.is_alphabetic() || "_&%!#@$".contains(c)
}

fn is_name_part(c: char) -> bool {
    c.is_alphanumeric() || "_%#@$".contains(c)
}

impl Lexer {
    pub fn new(source: &str) -> Self {
        Self {
            lines: source.lines().map(|l| l.trim_end_matches('\r').chars().collect()).collect(),
            line: 0,
            col: 0,
            previous: None,
            touching: false,
        }
    }

    pub fn source_line(&self, line: usize) -> Option<String> {
        self.lines.get(line.checked_sub(1)?).map(|l| l.iter().collect())
    }

    fn peek(&self, ahead: usize) -> Option<char> {
        self.lines.get(self.line)?.get(self.col + ahead).copied()
    }

    fn error(&self, message: impl Into<String>) -> Error {
        Error::new(ErrorKind::Syntax, message).at_line(self.line + 1)
    }

    /// Moves to the next significant character. A `*` in the first column
    /// makes the whole line a comment.
    fn skip_blank(&mut self) {
        while let Some(line) = self.lines.get(self.line) {
            if self.col >= line.len() || (self.col == 0 && line[0] == '*') {
                self.line += 1;
                self.col = 0;
                self.touching = false;
            } else if line[self.col].is_whitespace() {
                self.col += 1;
                self.touching = false;
            } else {
                return;
            }
        }
    }

    /// Ignores everything up to the next `;`, for `COMM`.
    pub fn skip_statement(&mut self) {
        loop {
            self.skip_blank();
            match self.peek(0) {
                None => return,
                Some(c) => {
                    self.col += 1;
                    if c == ';' {
                        self.previous = Some(Tok::Semicolon);
                        return;
                    }
                }
            }
        }
    }

    pub fn next_token(&mut self) -> Result<Token> {
        self.skip_blank();
        let line = self.line + 1;
        let tok = match self.peek(0) {
            None => Tok::End,
            Some(c) => self.scan(c)?,
        };
        self.previous = Some(tok.clone());
        self.touching = true;
        Ok(Token { tok, line })
    }

    fn scan(&mut self, c: char) -> Result<Tok> {
        let digit_at = |l: &Self, i| l.peek(i).is_some_and(|d: char| d.is_ascii_digit());
        let after_value = matches!(
            self.previous,
            Some(Tok::Int(_) | Tok::Real(_) | Tok::Str(_) | Tok::Name(_) | Tok::Close)
        );
        if c == '\'' {
            return self.scan_string();
        }
        if is_name_start(c) {
            return Ok(self.scan_name());
        }
        // `T.1.2`: digits glued to an index dot form an integer index.
        let index_position = self.touching && self.previous == Some(Tok::Dot);
        if c.is_ascii_digit() {
            return self.scan_number(!index_position);
        }
        if c == '.' {
            let glued_index = self.touching && after_value;
            if digit_at(self, 1) && !glued_index {
                return self.scan_number(true);
            }
            self.col += 1;
            return Ok(Tok::Dot);
        }
        if c == '+' || c == '-' {
            let number = digit_at(self, 1) || (self.peek(1) == Some('.') && digit_at(self, 2));
            // `A-1` subtracts, `PAS -1` carries a signed number.
            if number && !(self.touching && after_value) {
                return self.scan_number(true);
            }
        }
        let rest: String = (0..3).filter_map(|i| self.peek(i)).collect::<String>().to_uppercase();
        for (text, tok) in [
            ("<EG", Tok::Symbol("<EG")),
            (">EG", Tok::Symbol(">EG")),
            ("<=", Tok::Symbol("<EG")),
            (">=", Tok::Symbol(">EG")),
            ("**", Tok::Symbol("**")),
            ("<", Tok::Symbol("<")),
            (">", Tok::Symbol(">")),
            ("*", Tok::Symbol("*")),
            ("/", Tok::Symbol("/")),
            ("+", Tok::Symbol("+")),
            ("-", Tok::Symbol("-")),
            ("(", Tok::Open),
            (")", Tok::Close),
            ("=", Tok::Equal),
            (";", Tok::Semicolon),
        ] {
            if rest.starts_with(text) {
                self.col += text.len();
                return Ok(tok);
            }
        }
        Err(self.error(format!("caractere inattendu : {c}")))
    }

    fn scan_name(&mut self) -> Tok {
        let mut name = String::new();
        while let Some(c) = self.peek(0) {
            if name.is_empty() || is_name_part(c) {
                name.extend(c.to_uppercase());
                self.col += 1;
            } else {
                break;
            }
        }
        Tok::Name(name)
    }

    /// Quoted text ends on its line; a doubled quote stands for one quote.
    fn scan_string(&mut self) -> Result<Tok> {
        self.col += 1;
        let mut text = String::new();
        loop {
            match (self.peek(0), self.peek(1)) {
                (Some('\''), Some('\'')) => {
                    text.push('\'');
                    self.col += 2;
                }
                (Some('\''), _) => {
                    self.col += 1;
                    return Ok(Tok::Str(text));
                }
                (Some(c), _) => {
                    text.push(c);
                    self.col += 1;
                }
                (None, _) => return Err(self.error("chaine non terminee : il manque une apostrophe")),
            }
        }
    }

    fn scan_number(&mut self, allow_fraction: bool) -> Result<Tok> {
        let mut text = String::new();
        let mut real = false;
        if let Some(sign @ ('+' | '-')) = self.peek(0) {
            text.push(sign);
            self.col += 1;
        }
        self.take_digits(&mut text);
        if allow_fraction && self.peek(0) == Some('.') {
            real = true;
            text.push('.');
            self.col += 1;
            self.take_digits(&mut text);
        }
        if allow_fraction && matches!(self.peek(0), Some('E' | 'e' | 'D' | 'd')) {
            let signed = matches!(self.peek(1), Some('+' | '-'));
            let first_digit = if signed { 2 } else { 1 };
            if self.peek(first_digit).is_some_and(|c| c.is_ascii_digit()) {
                real = true;
                text.push('E');
                if signed {
                    text.extend(self.peek(1));
                }
                self.col += first_digit;
                self.take_digits(&mut text);
            }
        }
        if !real {
            return text.parse().map(Tok::Int).map_err(|_| self.error(format!("entier trop grand : {text}")));
        }
        match Real::literal(&text) {
            Some(v) if v.value().is_finite() => Ok(Tok::Real(v)),
            _ => Err(self.error(format!("flottant hors limites : {text}"))),
        }
    }

    fn take_digits(&mut self, text: &mut String) {
        while let Some(c) = self.peek(0).filter(char::is_ascii_digit) {
            text.push(c);
            self.col += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn real(text: &str) -> Tok {
        Tok::Real(Real::literal(text).unwrap())
    }

    fn lex(source: &str) -> Vec<Tok> {
        let mut lexer = Lexer::new(source);
        let mut out = Vec::new();
        loop {
            match lexer.next_token().unwrap().tok {
                Tok::End => return out,
                t => out.push(t),
            }
        }
    }

    fn name(s: &str) -> Tok {
        Tok::Name(s.into())
    }

    #[test]
    fn numbers_in_fortran_notation() {
        assert_eq!(
            lex("210.D9 1.E-6 2d0 1E-5 .5 -3 -.5 1. 7"),
            [
                real("210e9"),
                real("1e-6"),
                real("2.0"),
                real("1e-5"),
                real("0.5"),
                Tok::Int(-3),
                real("-0.5"),
                real("1.0"),
                Tok::Int(7)
            ]
        );
    }

    #[test]
    fn sign_belongs_to_number_unless_glued_to_a_value() {
        assert_eq!(lex("N-1"), [name("N"), Tok::Symbol("-"), Tok::Int(1)]);
        assert_eq!(lex("PAS -1"), [name("PAS"), Tok::Int(-1)]);
        assert_eq!(lex("C*-1"), [name("C"), Tok::Symbol("*"), Tok::Int(-1)]);
        assert_eq!(lex("A - 1"), [name("A"), Tok::Symbol("-"), Tok::Int(1)]);
    }

    #[test]
    fn table_indices() {
        assert_eq!(
            lex("T.1.2 T . 3.5 T.MODES.I. X"),
            [
                name("T"),
                Tok::Dot,
                Tok::Int(1),
                Tok::Dot,
                Tok::Int(2),
                name("T"),
                Tok::Dot,
                real("3.5"),
                name("T"),
                Tok::Dot,
                name("MODES"),
                Tok::Dot,
                name("I"),
                Tok::Dot,
                name("X")
            ]
        );
    }

    #[test]
    fn comments_strings_and_case() {
        assert_eq!(
            lex("* a comment ;\nab = 'l''Eau' ;\n* x\n 2 * 3"),
            [
                name("AB"),
                Tok::Equal,
                Tok::Str("l'Eau".into()),
                Tok::Semicolon,
                Tok::Int(2),
                Tok::Symbol("*"),
                Tok::Int(3)
            ]
        );
        assert_eq!(lex("'' ;"), [Tok::Str(String::new()), Tok::Semicolon]);
    }

    #[test]
    fn dollar_is_a_character_of_names() {
        assert_eq!(
            lex("$dom = A$b $ $$1 ;\n$ 2$ T.$k &AA$"),
            [
                name("$DOM"),
                Tok::Equal,
                name("A$B"),
                name("$"),
                name("$$1"),
                Tok::Semicolon,
                name("$"),
                Tok::Int(2),
                name("$"),
                name("T"),
                Tok::Dot,
                name("$K"),
                name("&AA$"),
            ]
        );
        // Glued to a name, it takes part in the usual reading of signs.
        assert_eq!(lex("$N-1"), [name("$N"), Tok::Symbol("-"), Tok::Int(1)]);
        // It starts no comment and stays as written in a text.
        assert_eq!(lex("'a$b;' ;\n* $ ;\n$ ;")[..2], [Tok::Str("a$b;".into()), Tok::Semicolon]);
        assert_eq!(lex("* $ ;\n$ ;"), [name("$"), Tok::Semicolon]);
    }

    #[test]
    fn comparison_symbols() {
        assert_eq!(
            lex("a <EG b >eg c <= d ** e"),
            [
                name("A"),
                Tok::Symbol("<EG"),
                name("B"),
                Tok::Symbol(">EG"),
                name("C"),
                Tok::Symbol("<EG"),
                name("D"),
                Tok::Symbol("**"),
                name("E")
            ]
        );
    }

    #[test]
    fn unterminated_string_reports_its_line() {
        let mut lexer = Lexer::new("A\n'oops");
        lexer.next_token().unwrap();
        assert_eq!(lexer.next_token().unwrap_err().line, Some(2));
    }
}

use crate::lexer::{Lexer, Tok, Token};
use gibiane_core::ast::{Expr, Param, Procedure, Stmt, StmtKind, Target};
use gibiane_core::{Error, ErrorKind, Result};
use std::rc::Rc;

/// Nesting beyond this is rejected instead of exhausting the stack.
const MAX_DEPTH: usize = 200;

pub struct Parser {
    lexer: Lexer,
    depth: usize,
    /// Line of the last `;` read.
    last_line: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Keyword {
    If,
    Else,
    EndIf,
    Loop,
    End,
    Quit,
    Iterate,
    Procedure,
    EndProcedure,
    Arguments,
    Respond,
    Comment,
}

/// Only the first four letters of a directive are significant.
fn keyword(tok: &Tok) -> Option<Keyword> {
    let (Tok::Name(word) | Tok::Str(word)) = tok else {
        return None;
    };
    let short: String = word.chars().take(4).collect();
    Some(match short.as_str() {
        "SI" => Keyword::If,
        "SINO" => Keyword::Else,
        "FINS" => Keyword::EndIf,
        "REPE" => Keyword::Loop,
        "FIN" => Keyword::End,
        "QUIT" => Keyword::Quit,
        "ITER" => Keyword::Iterate,
        "DEBP" => Keyword::Procedure,
        "FINP" => Keyword::EndProcedure,
        "ARGU" => Keyword::Arguments,
        "RESP" => Keyword::Respond,
        "COMM" => Keyword::Comment,
        _ => return None,
    })
}

fn syntax(line: usize, message: impl Into<String>) -> Error {
    Error::new(ErrorKind::Syntax, message).at_line(line)
}

fn describe(tok: &Tok) -> String {
    match tok {
        Tok::Int(v) => v.to_string(),
        Tok::Real(v) => v.value().to_string(),
        Tok::Str(s) => format!("'{s}'"),
        Tok::Name(s) => s.clone(),
        Tok::Symbol(s) => (*s).into(),
        Tok::Open => "(".into(),
        Tok::Close => ")".into(),
        Tok::Equal => "=".into(),
        Tok::Dot => ".".into(),
        Tok::Semicolon => ";".into(),
        Tok::End => "fin de fichier".into(),
    }
}

/// The tokens of one instruction, without its `;`.
struct Cursor {
    tokens: Vec<Token>,
    pos: usize,
    line: usize,
}

impl Cursor {
    fn peek(&self) -> Option<&Tok> {
        self.tokens.get(self.pos).map(|t| &t.tok)
    }

    fn next(&mut self) -> Option<Tok> {
        let t = self.tokens.get(self.pos)?;
        self.line = t.line;
        self.pos += 1;
        Some(t.tok.clone())
    }

    /// The block directive heading this instruction, unless the name is only
    /// being assigned to.
    fn directive(&self) -> Option<Keyword> {
        if self.tokens.iter().any(|t| t.tok == Tok::Equal) {
            return None;
        }
        keyword(&self.tokens[0].tok)
    }

    fn word(&mut self, what: &str) -> Result<String> {
        match self.next() {
            Some(Tok::Name(w)) => Ok(w),
            Some(Tok::Str(w)) => Ok(w.trim_end().to_uppercase()),
            _ => Err(syntax(self.line, format!("on attend {what}"))),
        }
    }

    fn finish(&self) -> Result<()> {
        match self.peek() {
            None => Ok(()),
            Some(t) => Err(syntax(self.line, format!("element inattendu : {}", describe(t)))),
        }
    }

    fn items(&mut self, depth: usize) -> Result<Vec<Expr>> {
        if depth > MAX_DEPTH {
            return Err(syntax(self.line, "parentheses trop imbriquees"));
        }
        let mut out = Vec::new();
        while let Some(tok) = self.peek() {
            if *tok == Tok::Close {
                break;
            }
            let mut item = self.primary(depth)?;
            while self.peek() == Some(&Tok::Dot) {
                self.next();
                let key = self.primary(depth)?;
                item = Expr::Index(Box::new(item), Box::new(key));
            }
            out.push(item);
        }
        Ok(out)
    }

    fn primary(&mut self, depth: usize) -> Result<Expr> {
        match self.next() {
            Some(Tok::Int(v)) => Ok(Expr::Int(v)),
            Some(Tok::Real(v)) => Ok(Expr::Real(v)),
            Some(Tok::Str(v)) => Ok(Expr::Str(v)),
            Some(Tok::Name(v)) => Ok(Expr::Name(v)),
            Some(Tok::Symbol(v)) => Ok(Expr::Symbol(v)),
            Some(Tok::Open) => {
                let line = self.line;
                let inner = self.items(depth + 1)?;
                match self.next() {
                    Some(Tok::Close) if inner.is_empty() => Err(syntax(line, "parentheses vides")),
                    Some(Tok::Close) => Ok(Expr::Group(inner)),
                    _ => Err(syntax(line, "parenthese ouverte jamais fermee")),
                }
            }
            Some(tok) => Err(syntax(self.line, format!("element inattendu : {}", describe(&tok)))),
            None => Err(syntax(self.line, "instruction incomplete")),
        }
    }

    /// Every remaining item; a stray `)` is an error.
    fn phrase(&mut self) -> Result<Vec<Expr>> {
        let items = self.items(0)?;
        self.finish()?;
        Ok(items)
    }

    fn type_name(&mut self) -> Result<String> {
        self.word("un nom de type")
    }

    fn targets(&mut self) -> Result<Vec<Target>> {
        let mut out = Vec::new();
        loop {
            match self.next() {
                Some(Tok::Equal) => {
                    return if out.is_empty() {
                        Err(syntax(self.line, "il manque un nom avant ="))
                    } else {
                        Ok(out)
                    };
                }
                Some(Tok::Name(name)) => {
                    let mut target = Target { name, path: Vec::new(), ty: None };
                    while self.peek() == Some(&Tok::Dot) {
                        self.next();
                        target.path.push(self.primary(0)?);
                    }
                    if self.peek() == Some(&Tok::Symbol("*")) {
                        self.next();
                        target.ty = Some(self.type_name()?);
                    }
                    out.push(target);
                }
                other => {
                    let text = other.as_ref().map_or_else(String::new, describe);
                    return Err(syntax(self.line, format!("on attend un nom avant =, pas {text}")));
                }
            }
        }
    }

    fn params(&mut self) -> Result<Vec<Param>> {
        let mut out = Vec::new();
        while self.peek().is_some() {
            let name = self.word("un nom d'argument")?;
            let required = match self.peek() {
                Some(Tok::Symbol("*")) => Some(true),
                Some(Tok::Symbol("/")) => Some(false),
                _ => None,
            };
            let ty = match required {
                Some(_) => {
                    self.next();
                    Some(self.type_name()?)
                }
                None => None,
            };
            out.push(Param { name, ty, required: required.unwrap_or(true) });
        }
        Ok(out)
    }
}

impl Parser {
    pub fn new(source: &str) -> Self {
        Self { lexer: Lexer::new(source), depth: 0, last_line: 0 }
    }

    pub fn source_line(&self, line: usize) -> Option<String> {
        self.lexer.source_line(line)
    }

    /// Parses a whole program without running it, up to the final `FIN ;`.
    pub fn check(source: &str) -> Result<()> {
        let mut parser = Self::new(source);
        while let Some((stmt, _)) = parser.next_statement()? {
            if stmt.kind == StmtKind::Stop {
                break;
            }
        }
        Ok(())
    }

    /// The next top-level statement and the last source line it covers, or
    /// `None` at the end of the file.
    pub fn next_statement(&mut self) -> Result<Option<(Stmt, usize)>> {
        let Some(mut c) = self.instruction()? else {
            return Ok(None);
        };
        let line = c.tokens[0].line;
        if let Some(Keyword::Else | Keyword::EndIf | Keyword::EndProcedure) = c.directive() {
            return Err(syntax(line, format!("{} sans debut de bloc", describe(&c.tokens[0].tok))));
        }
        let stmt = self.statement(&mut c)?;
        Ok(Some((stmt, self.last_line)))
    }

    /// Reads up to the next `;`, skipping comments and empty instructions.
    fn instruction(&mut self) -> Result<Option<Cursor>> {
        let mut tokens: Vec<Token> = Vec::new();
        loop {
            let token = self.lexer.next_token()?;
            match token.tok {
                Tok::End => {
                    return match tokens.first() {
                        None => Ok(None),
                        Some(first) => Err(syntax(first.line, "instruction sans ; final")),
                    };
                }
                Tok::Semicolon => {
                    self.last_line = token.line;
                    if let Some(first) = tokens.first() {
                        let line = first.line;
                        return Ok(Some(Cursor { tokens, pos: 0, line }));
                    }
                }
                _ => {
                    if tokens.is_empty() && keyword(&token.tok) == Some(Keyword::Comment) {
                        self.lexer.skip_statement();
                    } else {
                        tokens.push(token);
                    }
                }
            }
        }
    }

    fn statement(&mut self, c: &mut Cursor) -> Result<Stmt> {
        let line = c.tokens[0].line;
        if c.tokens.iter().any(|t| t.tok == Tok::Equal) {
            let targets = c.targets()?;
            let phrase = c.phrase()?;
            if phrase.is_empty() {
                return Err(syntax(line, "il manque une valeur apres ="));
            }
            return Ok(Stmt { line, kind: StmtKind::Assign(targets, phrase) });
        }
        let Some(directive) = c.directive() else {
            return Ok(Stmt { line, kind: StmtKind::Exec(c.phrase()?) });
        };
        c.next();
        let kind = match directive {
            Keyword::If => {
                let condition = c.phrase()?;
                self.conditional(line, condition)?
            }
            Keyword::Loop => {
                let mut items = c.phrase()?;
                let at = items
                    .iter()
                    .position(|e| matches!(e, Expr::Name(_) | Expr::Str(_)))
                    .ok_or_else(|| syntax(line, "REPETER sans nom de bloc"))?;
                let (Expr::Name(name) | Expr::Str(name)) = items.remove(at) else {
                    unreachable!("position() matched a name")
                };
                let name = name.trim_end().to_uppercase();
                let (body, _) = self.block(line, &format!("REPETER {name}"), |k, end| {
                    k == Keyword::End && end.tokens.len() > 1
                })?;
                StmtKind::Loop { name, count: items, body }
            }
            Keyword::Procedure => {
                let name = c.word("un nom de procedure")?;
                let params = c.params()?;
                let (body, mut end) =
                    self.block(line, &format!("DEBPROC {name}"), |k, _| k == Keyword::EndProcedure)?;
                end.next();
                let results_line = end.line;
                StmtKind::Define(Rc::new(Procedure {
                    name,
                    params,
                    body,
                    results: end.phrase()?,
                    results_line,
                }))
            }
            Keyword::Quit => StmtKind::Quit(c.word("un nom de bloc ou de procedure")?),
            Keyword::Iterate => StmtKind::Iterate(c.word("un nom de bloc")?),
            Keyword::Arguments => StmtKind::Arguments(c.params()?),
            Keyword::Respond => StmtKind::Respond(c.phrase()?),
            Keyword::End => match c.next() {
                None => StmtKind::Stop,
                Some(tok) => {
                    return Err(syntax(line, format!("FIN {} ne ferme aucun bloc ouvert", describe(&tok))));
                }
            },
            Keyword::Else | Keyword::EndIf | Keyword::EndProcedure => {
                return Err(syntax(line, "blocs mal imbriques"));
            }
            Keyword::Comment => unreachable!("comments are skipped by instruction()"),
        };
        c.finish()?;
        Ok(Stmt { line, kind })
    }

    /// The branches of a `SI` whose condition has been read. `SINON SI` chains
    /// another condition that shares the closing `FINSI`.
    fn conditional(&mut self, line: usize, condition: Vec<Expr>) -> Result<StmtKind> {
        let (then, mut end) = self.block(line, "SI", |k, _| matches!(k, Keyword::Else | Keyword::EndIf))?;
        let mut otherwise = Vec::new();
        if end.directive() == Some(Keyword::Else) {
            end.next();
            let at = end.line;
            match end.peek() {
                None => otherwise = self.block(line, "SINON", |k, _| k == Keyword::EndIf)?.0,
                Some(tok) if keyword(tok) == Some(Keyword::If) => {
                    end.next();
                    let condition = end.phrase()?;
                    self.depth += 1;
                    if self.depth > MAX_DEPTH {
                        return Err(syntax(at, "blocs trop imbriques"));
                    }
                    let nested = self.conditional(at, condition)?;
                    self.depth -= 1;
                    otherwise.push(Stmt { line: at, kind: nested });
                }
                Some(_) => end.finish()?,
            }
        }
        Ok(StmtKind::If { condition, then, otherwise })
    }

    /// Statements up to the directive accepted by `closes`, which is returned
    /// so the caller can read its operands.
    fn block(
        &mut self,
        start: usize,
        what: &str,
        closes: impl Fn(Keyword, &Cursor) -> bool,
    ) -> Result<(Vec<Stmt>, Cursor)> {
        self.depth += 1;
        if self.depth > MAX_DEPTH {
            return Err(syntax(start, "blocs trop imbriques"));
        }
        let mut body = Vec::new();
        loop {
            let Some(mut c) = self.instruction()? else {
                return Err(syntax(start, format!("bloc {what} jamais ferme")));
            };
            if c.directive().is_some_and(|k| closes(k, &c)) {
                self.depth -= 1;
                if let Some(name) = what.strip_prefix("REPETER ") {
                    check_loop_end(&c, name)?;
                }
                return Ok((body, c));
            }
            body.push(self.statement(&mut c)?);
        }
    }
}

fn check_loop_end(end: &Cursor, name: &str) -> Result<()> {
    let line = end.tokens[0].line;
    match &end.tokens[1].tok {
        Tok::Name(n) | Tok::Str(n) if n.trim_end().eq_ignore_ascii_case(name) => Ok(()),
        other => Err(syntax(line, format!("FIN {} alors que le bloc ouvert est {name}", describe(other)))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(source: &str) -> Result<Vec<Stmt>> {
        let mut parser = Parser::new(source);
        let mut out = Vec::new();
        while let Some((stmt, _)) = parser.next_statement()? {
            let stop = stmt.kind == StmtKind::Stop;
            out.push(stmt);
            if stop {
                break;
            }
        }
        Ok(out)
    }

    fn error(source: &str) -> (Option<usize>, String) {
        let e = parse(source).unwrap_err();
        assert_eq!(e.kind, ErrorKind::Syntax);
        (e.line, e.message)
    }

    #[test]
    fn multiple_and_indexed_targets() {
        let stmts = parse("A T . 'K' . 2 N*ENTIER = OP 1 ;").unwrap();
        let StmtKind::Assign(targets, items) = &stmts[0].kind else { panic!("{stmts:?}") };
        assert_eq!(targets.len(), 3);
        assert_eq!(targets[1].path, [Expr::Str("K".into()), Expr::Int(2)]);
        assert_eq!(targets[2].ty.as_deref(), Some("ENTIER"));
        assert_eq!(items, &[Expr::Name("OP".into()), Expr::Int(1)]);
    }

    #[test]
    fn nested_blocks_and_quoted_directives() {
        let stmts = parse(
            "'REPETER' B1 3 ;
 SI (A EGA 1) ; X = 1 ; SINON ; X = 2 ; FINSI ;
FIN B1 ;
FIN ;
garbage ' (",
        )
        .unwrap();
        assert_eq!(stmts.len(), 2);
        let StmtKind::Loop { name, body, .. } = &stmts[0].kind else { panic!("{stmts:?}") };
        assert_eq!(name, "B1");
        assert!(matches!(&body[0].kind,
            StmtKind::If { then, otherwise, .. } if then.len() == 1 && otherwise.len() == 1));
    }

    #[test]
    fn statements_span_lines_and_comments() {
        let mut p = Parser::new(
            "A = 1
* note
 + 2 ; COMM anything ' here ; B = 1 ;",
        );
        let (first, last) = p.next_statement().unwrap().unwrap();
        assert_eq!((first.line, last), (1, 3));
        assert_eq!(p.next_statement().unwrap().unwrap().0.line, 3);
    }

    #[test]
    fn procedure_signature() {
        let stmts = parse("DEBP P1 X*FLOTTANT N/ENTIER Z ; Y = X ; FINP Y ;").unwrap();
        let StmtKind::Define(p) = &stmts[0].kind else { panic!("{stmts:?}") };
        assert_eq!(p.name, "P1");
        assert_eq!(p.params.iter().map(|a| a.required).collect::<Vec<_>>(), [true, false, true]);
        assert_eq!(p.results, [Expr::Name("Y".into())]);
    }

    #[test]
    fn malformed_programs() {
        assert_eq!(
            error(
                "X = 1 ;
Y = (1 + 2 ;"
            )
            .0,
            Some(2)
        );
        assert_eq!(error("Y = 1 + 2 ) ;").0, Some(1));
        assert_eq!(error("Y = 1").1, "instruction sans ; final");
        assert_eq!(
            error(
                "SI VRAI ;
X = 1 ;"
            )
            .1,
            "bloc SI jamais ferme"
        );
        assert!(error("REPE B1 2 ; FIN B2 ;").1.contains("B1"));
        assert!(error("FINSI ;").1.contains("sans debut"));
        assert!(error("X = ;").1.contains("valeur"));
        assert!(error("= 3 ;").1.contains("nom"));
        assert!(error("X = () ;").1.contains("vides"));
        assert!(error("X = T . ;").1.contains("incomplete"));
    }

    #[test]
    fn deep_nesting_is_an_error_not_a_crash() {
        let source = format!("X = {}1{} ;", "(".repeat(100_000), ")".repeat(100_000));
        assert!(error(&source).1.contains("imbriquees"));
    }
}

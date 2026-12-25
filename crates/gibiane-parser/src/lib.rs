//! Lexer and statement parser for Gibiane.
//!
//! Statements are produced one at a time, as Cast3M reads its input: output
//! from valid lines appears before an error further down, and text after the
//! final `FIN ;` is never looked at.

mod lexer;
mod parser;

pub use parser::Parser;

/// Decodes a source file: UTF-8, or Latin-1 as in most historical decks.
pub fn decode(bytes: &[u8]) -> String {
    match std::str::from_utf8(bytes) {
        Ok(text) => text.to_owned(),
        Err(_) => bytes.iter().map(|&b| b as char).collect(),
    }
}

//! Fortran-style number formatting used by `MESS`, `LIST` and `CHAI`.

use crate::{Error, Result};

/// `1PEw.d` digits: one digit before the point.
pub fn scientific(value: f64, decimals: usize) -> String {
    if !value.is_finite() {
        return value.to_string().to_uppercase();
    }
    let text = format!("{value:.decimals$E}");
    let (mantissa, exponent) = text.split_once('E').unwrap_or((&text, "0"));
    format!("{mantissa}{}", exponent_field(exponent.parse().unwrap_or(0), 'E'))
}

/// The default rendering of a FLOTTANT, `1PE12.5` without padding.
pub fn default_real(value: f64) -> String {
    scientific(value, 5)
}

fn exponent_field(exponent: i32, letter: char) -> String {
    let sign = if exponent < 0 { '-' } else { '+' };
    let e = exponent.unsigned_abs();
    if e < 100 { format!("{letter}{sign}{e:02}") } else { format!("{sign}{e:03}") }
}

/// `Ew.d` digits: `0.ddd` mantissa.
fn fortran_exponent(value: f64, decimals: usize, letter: char) -> String {
    if value == 0.0 || !value.is_finite() || decimals == 0 {
        let body = if value.is_finite() { "0".repeat(decimals) } else { return value.to_string() };
        return format!("0.{body}{letter}+00");
    }
    let text = format!("{:.*E}", decimals - 1, value.abs());
    let (mantissa, exponent) = text.split_once('E').unwrap_or((&text, "0"));
    let digits: String = mantissa.chars().filter(|c| *c != '.').collect();
    let sign = if value < 0.0 { "-" } else { "" };
    let exponent = exponent.parse::<i32>().unwrap_or(0) + 1;
    format!("{sign}0.{digits}{}", exponent_field(exponent, letter))
}

/// One edit descriptor such as `E23.15`, `1PE12.5`, `F8.3`, `D12.5`, `I5`, `A4`.
#[derive(Clone, Debug, PartialEq)]
pub struct Format {
    plus: bool,
    one_digit: bool,
    letter: char,
    width: usize,
    decimals: usize,
}

impl Format {
    pub fn parse(text: &str) -> Result<Self> {
        let bad = || Error::value(format!("FORMAT illisible ou non disponible : {text}"));
        let upper = text.trim().to_uppercase();
        let mut body = upper.strip_prefix('(').and_then(|t| t.strip_suffix(')')).ok_or_else(bad)?.trim();
        let mut plus = false;
        if let Some(rest) = body.strip_prefix("SP,") {
            (plus, body) = (true, rest.trim());
        }
        let mut one_digit = false;
        if let Some(rest) = body.strip_prefix("1P") {
            (one_digit, body) = (true, rest.trim_start_matches(',').trim());
        }
        let letter = body.chars().next().ok_or_else(bad)?;
        if !"EDFIA".contains(letter) {
            return Err(bad());
        }
        let (width, decimals) = body[1..].split_once('.').unwrap_or((&body[1..], "0"));
        let format = Self {
            plus,
            one_digit,
            letter,
            width: width.parse().map_err(|_| bad())?,
            decimals: decimals.parse().map_err(|_| bad())?,
        };
        if format.width > 512 || format.decimals > 60 {
            return Err(bad());
        }
        Ok(format)
    }

    pub fn applies_to_reals(&self) -> bool {
        "EDF".contains(self.letter)
    }

    pub fn applies_to_ints(&self) -> bool {
        self.letter == 'I'
    }

    pub fn real(&self, value: f64) -> String {
        let mut text = match self.letter {
            'F' => format!("{value:.*}", self.decimals),
            letter if self.one_digit => scientific(value, self.decimals).replace('E', &letter.to_string()),
            letter => fortran_exponent(value, self.decimals, letter),
        };
        if self.plus && value >= 0.0 {
            text.insert(0, '+');
        }
        self.pad(&text)
    }

    /// Right-justifies, and fills with stars on overflow like Fortran.
    pub fn pad(&self, text: &str) -> String {
        let mut text = text.to_owned();
        if text.len() > self.width {
            text =
                text.replacen("0.", ".", usize::from(text.trim_start_matches(['-', '+']).starts_with("0.")));
        }
        if text.len() > self.width { "*".repeat(self.width) } else { format!("{text:>w$}", w = self.width) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fortran_descriptors() {
        let f = |fmt: &str, v: f64| Format::parse(fmt).unwrap().real(v);
        assert_eq!(f("(E23.15)", 9.523809523809523e-6), "  0.952380952380952E-05");
        assert_eq!(f("(E12.5)", -10000.0), "-0.10000E+05");
        assert_eq!(f("(D12.5)", 1.0), " 0.10000D+01");
        assert_eq!(f("(1PE12.5)", 25.86), " 2.58600E+01");
        assert_eq!(f("(SP,1PE10.3)", 25.86), "+2.586E+01");
        assert_eq!(f("(F6.2)", 25.86), " 25.86");
        assert_eq!(f("(F4.2)", 12345.6), "****");
        assert_eq!(f("(E12.5)", 0.0), " 0.00000E+00");
        assert_eq!(f("(E12.5)", 9.999999e9), " 0.10000E+11");
        assert_eq!(f("(E13.5)", 1e-120), "  0.10000-119");
        assert!(Format::parse("(G12.5)").is_err());
        assert!(Format::parse("E12.5").is_err());
    }
}

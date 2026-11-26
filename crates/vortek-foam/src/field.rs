//! Field files as OpenFOAM writes them (`volScalarField`, `volVectorField`,
//! ...), in ascii or binary: the internal field and each patch's `value`.
//!
//! Binary files are text with the lists of numbers as raw bytes in
//! between, which no text parser reads; this one reads tokens from bytes
//! and takes a list's bytes whole when the header says `format binary`.
//! Only little-endian files with 64-bit scalars are read, which is what
//! OpenFOAM writes on every common machine (`arch "LSB;label=32;scalar=64"`).

use std::fmt;

/// Numbers per cell or face: `components` of them per value.
#[derive(Clone, Debug, PartialEq)]
pub enum Values {
    /// One value for all.
    Uniform(Vec<f64>),
    /// A value for each, one after the other.
    List(Vec<f64>),
}

impl Values {
    /// Values for `n` cells or faces: a uniform value repeated.
    pub fn expand(&self, n: usize) -> Vec<f64> {
        match self {
            Values::Uniform(v) => v.iter().copied().cycle().take(v.len() * n).collect(),
            Values::List(v) => v.clone(),
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Field {
    /// Numbers per value: 1 scalar, 3 vector, 6 symmetric tensor, 9 tensor.
    pub components: usize,
    pub internal: Values,
    /// Each patch's `value`, where it has one, in file order.
    pub patches: Vec<(String, Option<Values>)>,
}

impl Field {
    pub fn patch(&self, name: &str) -> Option<&Values> {
        self.patches.iter().find(|(n, _)| n == name).and_then(|(_, v)| v.as_ref())
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FieldError(pub String);

impl fmt::Display for FieldError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for FieldError {}

fn err<T>(m: impl Into<String>) -> Result<T, FieldError> {
    Err(FieldError(m.into()))
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Tok<'a> {
    Word(&'a [u8]),
    Str(&'a [u8]),
    Punct(u8),
    End,
}

struct Reader<'a> {
    b: &'a [u8],
    pos: usize,
    binary: bool,
}

fn components(kind: &[u8]) -> Option<usize> {
    Some(match kind {
        b"scalar" | b"sphericalTensor" => 1,
        b"vector" => 3,
        b"symmTensor" => 6,
        b"tensor" => 9,
        _ => return None,
    })
}

impl<'a> Reader<'a> {
    fn skip(&mut self) {
        loop {
            while self.pos < self.b.len() && self.b[self.pos].is_ascii_whitespace() {
                self.pos += 1;
            }
            if self.b[self.pos..].starts_with(b"//") {
                while self.pos < self.b.len() && self.b[self.pos] != b'\n' {
                    self.pos += 1;
                }
            } else if self.b[self.pos..].starts_with(b"/*") {
                match self.b[self.pos + 2..].windows(2).position(|w| w == b"*/") {
                    Some(i) => self.pos += 2 + i + 2,
                    None => self.pos = self.b.len(),
                }
            } else {
                return;
            }
        }
    }

    fn next(&mut self) -> Tok<'a> {
        self.skip();
        let Some(&c) = self.b.get(self.pos) else { return Tok::End };
        let start = self.pos;
        match c {
            b'{' | b'}' | b'(' | b')' | b'[' | b']' | b';' => {
                self.pos += 1;
                Tok::Punct(c)
            }
            b'"' => {
                self.pos += 1;
                while self.pos < self.b.len() && self.b[self.pos] != b'"' {
                    self.pos += if self.b[self.pos] == b'\\' { 2 } else { 1 };
                }
                self.pos = (self.pos + 1).min(self.b.len());
                Tok::Str(&self.b[start..self.pos])
            }
            _ => {
                let numeric = c.is_ascii_digit()
                    || ((c == b'-' || c == b'+' || c == b'.')
                        && self.b.get(self.pos + 1).is_some_and(u8::is_ascii_digit));
                // Balanced parentheses belong to the word: `grad(U)`.
                let mut depth = 0usize;
                while let Some(&c) = self.b.get(self.pos) {
                    if c.is_ascii_whitespace()
                        || matches!(c, b'{' | b'}' | b'[' | b']' | b';' | b'"')
                        || (c == b'(' && numeric)
                    {
                        break;
                    }
                    match c {
                        b'(' => depth += 1,
                        b')' if depth == 0 => break,
                        b')' => depth -= 1,
                        _ => {}
                    }
                    self.pos += 1;
                }
                Tok::Word(&self.b[start..self.pos])
            }
        }
    }

    fn number(&mut self) -> Result<f64, FieldError> {
        match self.next() {
            Tok::Word(w) => {
                std::str::from_utf8(w).ok().and_then(|s| s.parse().ok()).ok_or_else(|| self.bad("a number"))
            }
            _ => Err(self.bad("a number")),
        }
    }

    fn bad(&self, what: &str) -> FieldError {
        FieldError(format!("expected {what} at byte {}", self.pos))
    }

    fn expect(&mut self, p: u8) -> Result<(), FieldError> {
        if self.next() == Tok::Punct(p) { Ok(()) } else { Err(self.bad(&format!("`{}`", p as char))) }
    }

    /// One value of `n` components: a number, or `(a b c)`.
    fn value(&mut self, n: usize, out: &mut Vec<f64>) -> Result<(), FieldError> {
        if n == 1 {
            out.push(self.number()?);
            return Ok(());
        }
        self.expect(b'(')?;
        for _ in 0..n {
            out.push(self.number()?);
        }
        self.expect(b')')
    }

    /// After `uniform` or `nonuniform`: the values, up to the `;`.
    fn values(&mut self, how: &[u8]) -> Result<(Values, usize), FieldError> {
        if how == b"uniform" {
            // A scalar, or a parenthesised vector or tensor.
            let save = self.pos;
            let mut v = Vec::new();
            if self.next() == Tok::Punct(b'(') {
                loop {
                    let mark = self.pos;
                    if self.next() == Tok::Punct(b')') {
                        break;
                    }
                    self.pos = mark;
                    v.push(self.number()?);
                }
            } else {
                self.pos = save;
                v.push(self.number()?);
            }
            let n = v.len();
            return Ok((Values::Uniform(v), n));
        }
        // nonuniform List<kind> count ( ... )  or  count{ value }
        let Tok::Word(list) = self.next() else { return Err(self.bad("List<...>")) };
        let kind =
            list.strip_prefix(b"List<").and_then(|k| k.strip_suffix(b">")).ok_or_else(|| self.bad("List<...>"))?;
        let n = components(kind)
            .ok_or_else(|| FieldError(format!("unknown list type {}", String::from_utf8_lossy(kind))))?;
        let count = self.number()? as usize;
        let mut v = Vec::with_capacity(count * n);
        let mark = self.pos;
        match self.next() {
            // An empty list may come without brackets: `List<vector> 0;`.
            Tok::Punct(b';') if count == 0 => {
                self.pos = mark;
                return Ok((Values::List(v), n));
            }
            Tok::Punct(b'{') => {
                let mut one = Vec::new();
                self.value(n, &mut one)?;
                self.expect(b'}')?;
                return Ok((Values::Uniform(one), n));
            }
            Tok::Punct(b'(') if self.binary && count > 0 => {
                let bytes = count * n * 8;
                let data = self.b.get(self.pos..self.pos + bytes).ok_or_else(|| self.bad("the list's bytes"))?;
                v.extend(data.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().expect("chunks of 8"))));
                self.pos += bytes;
                self.expect(b')')?;
            }
            Tok::Punct(b'(') => {
                for _ in 0..count {
                    self.value(n, &mut v)?;
                }
                self.expect(b')')?;
            }
            _ => return Err(self.bad("`(` or `{`")),
        }
        Ok((Values::List(v), n))
    }

    /// Skips a value up to its `;`, nested braces and binary lists included.
    fn skip_entry(&mut self) -> Result<(), FieldError> {
        let mut depth = 0usize;
        loop {
            match self.next() {
                Tok::End => return err("the file ends inside an entry"),
                Tok::Punct(b';') if depth == 0 => return Ok(()),
                Tok::Punct(b'{' | b'(') => depth += 1,
                Tok::Punct(b'}' | b')') => {
                    if depth == 0 {
                        return err("unbalanced brackets");
                    }
                    depth -= 1;
                }
                Tok::Word(w) if w == b"nonuniform" => {
                    self.values(w)?;
                }
                _ => {}
            }
        }
    }
}

/// Reads a field file.
pub fn read_field(bytes: &[u8]) -> Result<Field, FieldError> {
    let mut r = Reader { b: bytes, pos: 0, binary: false };
    let mut internal = None;
    let mut components = 0;
    let mut patches = Vec::new();
    loop {
        let key = match r.next() {
            Tok::End => break,
            Tok::Word(w) => w,
            t => return err(format!("expected an entry, found {t:?} at byte {}", r.pos)),
        };
        if key.starts_with(b"#") {
            // A directive: to the end of its line.
            while r.pos < bytes.len() && bytes[r.pos] != b'\n' {
                r.pos += 1;
            }
            continue;
        }
        match key {
            b"FoamFile" => {
                r.expect(b'{')?;
                loop {
                    match r.next() {
                        Tok::Punct(b'}') => break,
                        Tok::Word(b"format") => {
                            r.binary = r.next() == Tok::Word(b"binary");
                            r.skip_entry()?;
                        }
                        Tok::Word(b"arch") => {
                            if let Tok::Str(a) = r.next() {
                                let a = String::from_utf8_lossy(a);
                                if a.contains("MSB") || a.contains("scalar=32") {
                                    return err(format!("binary files with arch {a} are not read"));
                                }
                            }
                            r.skip_entry()?;
                        }
                        Tok::End => return err("the header is not closed"),
                        _ => r.skip_entry()?,
                    }
                }
            }
            b"internalField" => {
                let Tok::Word(how) = r.next() else { return Err(r.bad("uniform or nonuniform")) };
                let (v, n) = r.values(how)?;
                components = n;
                internal = Some(v);
                r.expect(b';')?;
            }
            b"boundaryField" => {
                r.expect(b'{')?;
                loop {
                    let name = match r.next() {
                        Tok::Punct(b'}') => break,
                        Tok::Word(w) | Tok::Str(w) => String::from_utf8_lossy(w).trim_matches('"').to_owned(),
                        _ => return Err(r.bad("a patch")),
                    };
                    r.expect(b'{')?;
                    let mut value = None;
                    loop {
                        match r.next() {
                            Tok::Punct(b'}') => break,
                            Tok::Word(b"value") => {
                                let Tok::Word(how) = r.next() else { return Err(r.bad("uniform or nonuniform")) };
                                value = Some(r.values(how)?.0);
                                r.expect(b';')?;
                            }
                            Tok::Word(w) if w.starts_with(b"#") => {
                                while r.pos < bytes.len() && bytes[r.pos] != b'\n' {
                                    r.pos += 1;
                                }
                            }
                            Tok::Word(_) => r.skip_entry()?,
                            _ => return Err(r.bad("an entry")),
                        }
                    }
                    patches.push((name, value));
                }
            }
            _ => {
                let mark = r.pos;
                if r.next() == Tok::Punct(b'{') {
                    // A sub-dictionary nobody asked for.
                    let mut depth = 1;
                    while depth > 0 {
                        match r.next() {
                            Tok::Punct(b'{') => depth += 1,
                            Tok::Punct(b'}') => depth -= 1,
                            Tok::Word(w) if w == b"nonuniform" => {
                                r.values(w)?;
                            }
                            Tok::End => return err("a dictionary is not closed"),
                            _ => {}
                        }
                    }
                } else {
                    r.pos = mark;
                    r.skip_entry()?;
                }
            }
        }
    }
    let internal = internal.ok_or_else(|| FieldError("no internalField".into()))?;
    Ok(Field { components, internal, patches })
}

#[cfg(test)]
mod tests {
    use super::*;

    const HEADER_ASCII: &str =
        "FoamFile\n{\n    version 2.0;\n    format ascii;\n    class volVectorField;\n    object U;\n}\n";

    #[test]
    fn ascii_lists_uniform_values_and_patches() {
        let text = format!(
            "{HEADER_ASCII}dimensions [0 1 -1 0 0 0 0];\n\ninternalField nonuniform List<vector> 2((1 2 3) (4.5 -6e-1 7));\n\nboundaryField\n{{\n    inlet {{ type fixedValue; value uniform (1 0 0); }}\n    outlet {{ type inletOutlet; inletValue uniform (0 0 0); value nonuniform List<vector> 1((9 8 7)); }}\n    wall {{ type noSlip; }}\n    sym {{ type symmetry; value nonuniform List<vector> 2{{(0 1 0)}}; }}\n}}\n"
        );
        let f = read_field(text.as_bytes()).unwrap();
        assert_eq!(f.components, 3);
        assert_eq!(f.internal, Values::List(vec![1.0, 2.0, 3.0, 4.5, -0.6, 7.0]));
        assert_eq!(f.patch("inlet"), Some(&Values::Uniform(vec![1.0, 0.0, 0.0])));
        assert_eq!(f.patch("outlet"), Some(&Values::List(vec![9.0, 8.0, 7.0])));
        assert_eq!(f.patch("wall"), None);
        assert_eq!(f.patch("sym").unwrap().expand(2), vec![0.0, 1.0, 0.0, 0.0, 1.0, 0.0]);
    }

    #[test]
    fn binary_lists() {
        let mut b = Vec::new();
        b.extend_from_slice(b"FoamFile\n{\n    version 2.0;\n    format binary;\n    arch \"LSB;label=32;scalar=64\";\n    class volScalarField;\n    object p;\n}\n\ninternalField   nonuniform List<scalar> 3(");
        for x in [1.5f64, -2.0, 1e-300] {
            b.extend_from_slice(&x.to_le_bytes());
        }
        // A byte that looks like a `;` or `)` inside the data must not matter.
        b.extend_from_slice(b");\nboundaryField\n{\n    body\n    {\n        type calculated;\n        value nonuniform List<scalar> 1(");
        b.extend_from_slice(&f64::from_le_bytes(*b";;;)))((").to_le_bytes());
        b.extend_from_slice(b");\n    }\n}\n");
        let f = read_field(&b).unwrap();
        assert_eq!(f.internal, Values::List(vec![1.5, -2.0, 1e-300]));
        assert_eq!(f.patch("body"), Some(&Values::List(vec![f64::from_le_bytes(*b";;;)))((")])));
    }

    #[test]
    fn empty_lists_without_brackets() {
        let f = read_field(b"FoamFile { format binary; }\ninternalField uniform (0 0 0);\nboundaryField\n{\n    domain { type calculated; value nonuniform List<vector> 0; }\n    other { type calculated; value nonuniform List<vector> 0(); }\n}\n").unwrap();
        assert_eq!(f.patch("domain"), Some(&Values::List(vec![])));
        assert_eq!(f.patch("other"), Some(&Values::List(vec![])));
    }

    #[test]
    fn uniform_scalar_and_errors() {
        let f =
            read_field(b"FoamFile { format ascii; object grad(U); }\ninternalField uniform 0.06;\nboundaryField { }\n")
                .unwrap();
        assert_eq!((f.components, f.internal), (1, Values::Uniform(vec![0.06])));
        assert!(read_field(b"FoamFile { format ascii; }\nboundaryField { }\n").is_err());
        assert!(
            read_field(b"FoamFile { format binary; arch \"MSB;label=32;scalar=64\"; }\ninternalField uniform 1;\n")
                .is_err()
        );
    }
}

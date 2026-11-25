//! Writing OpenFOAM dictionaries.
//!
//! [`Dict`] collects entries in order; [`foam_file`] writes a whole file
//! with its header, laid out the way OpenFOAM writes them: keywords padded
//! to column 17, braces of sub-dictionaries on lines of their own, a blank
//! line around each sub-dictionary.

/// A dictionary being built. Values are given in OpenFOAM syntax; see
/// [`num`] and [`vector`] for numbers.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Dict {
    items: Vec<Item>,
}

#[derive(Clone, Debug, PartialEq)]
enum Item {
    Entry(String, String),
    Dict(String, Dict),
    /// A line as it is: a directive or a comment.
    Line(String),
}

const KEY_WIDTH: usize = 16;

impl Dict {
    pub fn new() -> Dict {
        Dict::default()
    }

    /// `key value;`, replacing an entry of the same key. Keys are written
    /// as given: quote regular expressions yourself (`"\"(U|k)\""`).
    pub fn set(&mut self, key: impl Into<String>, value: impl Into<String>) -> &mut Dict {
        let (key, value) = (key.into(), value.into());
        match self.items.iter_mut().find(|i| matches!(i, Item::Entry(k, _) | Item::Dict(k, _) if *k == key)) {
            Some(slot) => *slot = Item::Entry(key, value),
            None => self.items.push(Item::Entry(key, value)),
        }
        self
    }

    /// The sub-dictionary `key`, created at the end if missing.
    pub fn dict(&mut self, key: impl Into<String>) -> &mut Dict {
        let key = key.into();
        let i = match self.items.iter().position(|i| matches!(i, Item::Dict(k, _) if *k == key)) {
            Some(i) => i,
            None => {
                self.items.push(Item::Dict(key, Dict::new()));
                self.items.len() - 1
            }
        };
        match &mut self.items[i] {
            Item::Dict(_, d) => d,
            _ => unreachable!("position found a dictionary"),
        }
    }

    /// A line as it is, such as `#includeEtc "caseDicts/setConstraintTypes"`
    /// or a `// comment`.
    pub fn line(&mut self, text: impl Into<String>) -> &mut Dict {
        self.items.push(Item::Line(text.into()));
        self
    }

    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    /// The entries as text, at the top level.
    pub fn render(&self) -> String {
        let mut out = String::new();
        self.write(&mut out, 0);
        out
    }

    fn write(&self, out: &mut String, depth: usize) {
        let indent = "    ".repeat(depth);
        for (n, item) in self.items.iter().enumerate() {
            let is_dict = |i: &Item| matches!(i, Item::Dict(..));
            if n > 0 && (is_dict(item) || is_dict(&self.items[n - 1])) {
                out.push('\n');
            }
            match item {
                Item::Entry(k, v) => {
                    let pad = KEY_WIDTH.saturating_sub(k.chars().count()).max(1);
                    out.push_str(&format!("{indent}{k}{}{v};\n", " ".repeat(pad)));
                }
                Item::Dict(k, d) => {
                    out.push_str(&format!("{indent}{k}\n{indent}{{\n"));
                    d.write(out, depth + 1);
                    out.push_str(&format!("{indent}}}\n"));
                }
                Item::Line(l) => out.push_str(&format!("{indent}{l}\n")),
            }
        }
    }
}

/// A number the way people read it: eight significant digits at most (no
/// `0.24000000000000005`), plain where that is short, with an exponent
/// where not. Integral values have no decimal point.
pub fn num(x: f64) -> String {
    let x: f64 = format!("{x:.7e}").parse().unwrap_or(x);
    if x == 0.0 {
        "0".into()
    } else if (1e-3..1e7).contains(&x.abs()) {
        format!("{x}")
    } else {
        format!("{x:e}")
    }
}

/// `(x y z)`.
pub fn vector(v: [f64; 3]) -> String {
    format!("({} {} {})", num(v[0]), num(v[1]), num(v[2]))
}

/// A whole dictionary file: a banner, the `FoamFile` header, the body.
pub fn foam_file(class: &str, location: &str, object: &str, body: &Dict) -> String {
    let mut out = String::new();
    out.push_str(&format!("/*{}*- C++ -*{}*\\\n", "-".repeat(32), "-".repeat(34)));
    out.push_str(&format!("| {:<75} |\n", "Written by Vortek. Files changed by hand are kept as they are."));
    out.push_str(&format!("\\*{}*/\n", "-".repeat(75)));
    let mut header = Dict::new();
    header.set("version", "2.0").set("format", "ascii").set("class", class);
    if !location.is_empty() {
        header.set("location", format!("\"{location}\""));
    }
    header.set("object", object);
    let mut top = Dict::new();
    top.items.push(Item::Dict("FoamFile".into(), header));
    out.push_str(&top.render());
    out.push_str(&format!("// {}//\n\n", "* ".repeat(37)));
    out.push_str(&body.render());
    out.push_str(&format!("\n// {} //\n", "*".repeat(73)));
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dict::Document;

    #[test]
    fn numbers() {
        assert_eq!(num(0.0), "0");
        assert_eq!(num(40.0), "40");
        assert_eq!(num(-0.5), "-0.5");
        assert_eq!(num(1.5e-5), "1.5e-5");
        assert_eq!(num(1.204), "1.204");
        assert_eq!(num(2.5e8), "2.5e8");
        assert_eq!(vector([40.0, 0.0, -1e-6]), "(40 0 -1e-6)");
        assert_eq!(num(1.5 * (40.0f64 * 0.01).powi(2)), "0.24");
        assert_eq!(num(1.0 / 3.0), "0.33333333");
    }

    #[test]
    fn layout_and_reading_back() {
        let mut d = Dict::new();
        d.dict("solvers").dict("p").set("solver", "GAMG").set("tolerance", num(1e-7));
        d.dict("solvers").dict("\"(U|k|omega)\"").set("solver", "smoothSolver");
        d.dict("SIMPLE").set("nNonOrthogonalCorrectors", "1").set("consistent", "yes");
        d.set("note", "1").set("note", "2");
        assert_eq!(
            d.render(),
            "solvers\n{\n    p\n    {\n        solver          GAMG;\n        tolerance       1e-7;\n    }\n\n    \"(U|k|omega)\"\n    {\n        solver          smoothSolver;\n    }\n}\n\nSIMPLE\n{\n    nNonOrthogonalCorrectors 1;\n    consistent      yes;\n}\n\nnote            2;\n"
        );
        let file = foam_file("dictionary", "system", "fvSolution", &d);
        assert!(file.lines().all(|l| l.chars().count() <= 79), "{file}");
        let doc = Document::parse(&file).unwrap();
        assert_eq!(doc.value_text(doc.get("FoamFile/object").unwrap()), "fvSolution");
        assert_eq!(doc.value_text(doc.get("FoamFile/location").unwrap()), "\"system\"");
        assert_eq!(doc.value_text(doc.get("solvers/(U|k|omega)/solver").unwrap()), "smoothSolver");
    }
}

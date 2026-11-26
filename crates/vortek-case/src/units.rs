//! Quantities with units, as people write them: `"40 m/s"`, `"1 mm"`,
//! `"10 l/min"`, `"1.81e-5 Pa s"`, `"20 C"`, `"(40 0 0) m/s"`.
//!
//! A value is a number followed by a unit expression: unit symbols
//! multiplied by blanks or `*`, divided by `/`, with powers as `m^2`, `m2`
//! or `m^-1`. Everything is converted to SI. A number without a unit is
//! taken to be in SI already. Temperatures in degrees Celsius or Fahrenheit
//! (`"20 C"`, `"68 F"`) are absolute and become kelvin; they cannot be
//! combined with other units.

use std::f64::consts::PI;
use std::fmt;

/// Exponents of the seven SI base dimensions, in OpenFOAM's order: mass,
/// length, time, temperature, amount of substance, current, luminous
/// intensity.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Dims(pub [i8; 7]);

const fn dims(m: i8, l: i8, t: i8, k: i8) -> Dims {
    Dims([m, l, t, k, 0, 0, 0])
}

impl Dims {
    pub const NONE: Dims = dims(0, 0, 0, 0);
    pub const LENGTH: Dims = dims(0, 1, 0, 0);
    pub const AREA: Dims = dims(0, 2, 0, 0);
    pub const TIME: Dims = dims(0, 0, 1, 0);
    pub const MASS: Dims = dims(1, 0, 0, 0);
    pub const TEMPERATURE: Dims = dims(0, 0, 0, 1);
    pub const VELOCITY: Dims = dims(0, 1, -1, 0);
    pub const VOLUME_FLOW: Dims = dims(0, 3, -1, 0);
    pub const MASS_FLOW: Dims = dims(1, 0, -1, 0);
    pub const PRESSURE: Dims = dims(1, -1, -2, 0);
    pub const DENSITY: Dims = dims(1, -3, 0, 0);
    pub const DYNAMIC_VISCOSITY: Dims = dims(1, -1, -1, 0);
    pub const KINEMATIC_VISCOSITY: Dims = dims(0, 2, -1, 0);
    pub const FREQUENCY: Dims = dims(0, 0, -1, 0);

    fn times(self, other: Dims, power: i8) -> Dims {
        let mut d = self.0;
        for (a, b) in d.iter_mut().zip(other.0) {
            *a += b * power;
        }
        Dims(d)
    }

    /// What a quantity of these dimensions is, for messages: `"a velocity"`.
    pub fn name(self) -> Option<&'static str> {
        Some(match self {
            Dims::NONE => "a plain number",
            Dims::LENGTH => "a length",
            Dims::AREA => "an area",
            Dims::TIME => "a time",
            Dims::MASS => "a mass",
            Dims::TEMPERATURE => "a temperature",
            Dims::VELOCITY => "a velocity",
            Dims::VOLUME_FLOW => "a volume flow rate",
            Dims::MASS_FLOW => "a mass flow rate",
            Dims::PRESSURE => "a pressure",
            Dims::DENSITY => "a density",
            Dims::DYNAMIC_VISCOSITY => "a dynamic viscosity",
            Dims::KINEMATIC_VISCOSITY => "a kinematic viscosity",
            Dims::FREQUENCY => "a frequency or angular velocity",
            _ => return None,
        })
    }

    /// The SI unit: `"m/s"`, `"kg/m^3"`, `"1"` for none.
    pub fn si_unit(self) -> String {
        const SYMBOLS: [&str; 7] = ["kg", "m", "s", "K", "mol", "A", "cd"];
        let part = |sign: i8| {
            let mut out = Vec::new();
            for (sym, &e) in SYMBOLS.iter().zip(&self.0) {
                if e * sign > 0 {
                    let e = e * sign;
                    out.push(if e == 1 { (*sym).to_owned() } else { format!("{sym}^{e}") });
                }
            }
            out.join(" ")
        };
        let (num, den) = (part(1), part(-1));
        match (num.is_empty(), den.is_empty()) {
            (true, true) => "1".into(),
            (false, true) => num,
            (true, false) => format!("1/{den}"),
            (false, false) => format!("{num}/{den}"),
        }
    }
}

impl fmt::Display for Dims {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.name() {
            Some(name) => write!(f, "{name} ({})", self.si_unit()),
            None => write!(f, "a quantity in {}", self.si_unit()),
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct UnitError(pub String);

impl fmt::Display for UnitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for UnitError {}

fn err<T>(message: impl Into<String>) -> Result<T, UnitError> {
    Err(UnitError(message.into()))
}

/// Symbol, factor to SI, dimensions.
const UNITS: &[(&str, f64, Dims)] = &[
    ("m", 1.0, Dims::LENGTH),
    ("mm", 1e-3, Dims::LENGTH),
    ("cm", 1e-2, Dims::LENGTH),
    ("km", 1e3, Dims::LENGTH),
    ("um", 1e-6, Dims::LENGTH),
    ("µm", 1e-6, Dims::LENGTH),
    ("in", 0.0254, Dims::LENGTH),
    ("ft", 0.3048, Dims::LENGTH),
    ("kg", 1.0, Dims::MASS),
    ("g", 1e-3, Dims::MASS),
    ("s", 1.0, Dims::TIME),
    ("ms", 1e-3, Dims::TIME),
    ("min", 60.0, Dims::TIME),
    ("h", 3600.0, Dims::TIME),
    ("K", 1.0, Dims::TEMPERATURE),
    ("mol", 1.0, Dims([0, 0, 0, 0, 1, 0, 0])),
    ("A", 1.0, Dims([0, 0, 0, 0, 0, 1, 0])),
    ("cd", 1.0, Dims([0, 0, 0, 0, 0, 0, 1])),
    ("l", 1e-3, dims(0, 3, 0, 0)),
    ("L", 1e-3, dims(0, 3, 0, 0)),
    ("ml", 1e-6, dims(0, 3, 0, 0)),
    ("mL", 1e-6, dims(0, 3, 0, 0)),
    ("N", 1.0, dims(1, 1, -2, 0)),
    ("Pa", 1.0, Dims::PRESSURE),
    ("kPa", 1e3, Dims::PRESSURE),
    ("MPa", 1e6, Dims::PRESSURE),
    ("mbar", 1e2, Dims::PRESSURE),
    ("bar", 1e5, Dims::PRESSURE),
    ("atm", 101_325.0, Dims::PRESSURE),
    ("psi", 6_894.757_293_168_361, Dims::PRESSURE),
    ("J", 1.0, dims(1, 2, -2, 0)),
    ("W", 1.0, dims(1, 2, -3, 0)),
    ("kW", 1e3, dims(1, 2, -3, 0)),
    ("Hz", 1.0, Dims::FREQUENCY),
    // Angular velocity in rad/s, the way OpenFOAM wants it.
    ("rpm", 2.0 * PI / 60.0, Dims::FREQUENCY),
    ("rps", 2.0 * PI, Dims::FREQUENCY),
    ("rad", 1.0, Dims::NONE),
    ("deg", PI / 180.0, Dims::NONE),
    ("°", PI / 180.0, Dims::NONE),
    ("%", 0.01, Dims::NONE),
];

/// A number and, if one was written, the dimensions of its unit.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Quantity {
    /// In SI units.
    pub value: f64,
    /// `None` if no unit was written.
    pub dims: Option<Dims>,
}

impl Quantity {
    /// The value in SI, if the dimensions are `want` or no unit was given.
    pub fn expect(self, want: Dims, text: &str) -> Result<f64, UnitError> {
        match self.dims {
            None => Ok(self.value),
            Some(d) if d == want => Ok(self.value),
            Some(d) => err(format!("`{text}` is {d}, but {want} is needed")),
        }
    }
}

/// The length of the number at the start of `s`.
fn number_len(s: &str) -> usize {
    let b = s.as_bytes();
    let mut i = 0;
    if matches!(b.first(), Some(b'+' | b'-')) {
        i += 1;
    }
    let digits = |i: &mut usize| {
        let start = *i;
        while b.get(*i).is_some_and(u8::is_ascii_digit) {
            *i += 1;
        }
        *i > start
    };
    let mut any = digits(&mut i);
    if b.get(i) == Some(&b'.') {
        i += 1;
        any |= digits(&mut i);
    }
    if !any {
        return 0;
    }
    if matches!(b.get(i), Some(b'e' | b'E')) {
        let mut j = i + 1;
        if matches!(b.get(j), Some(b'+' | b'-')) {
            j += 1;
        }
        if digits(&mut j) {
            i = j;
        }
    }
    i
}

/// Factor and dimensions of a unit expression such as `kg/m^3` or `Pa s`.
fn parse_unit(unit: &str) -> Result<(f64, Dims), UnitError> {
    let (num, rest) = match unit.split_once('/') {
        Some((n, r)) => (n, Some(r)),
        None => (unit, None),
    };
    let mut denominators: Vec<&str> = Vec::new();
    if let Some(rest) = rest {
        let rest = rest.trim();
        match rest.strip_prefix('(').and_then(|r| r.strip_suffix(')')) {
            Some(inner) => denominators.push(inner),
            None => denominators.extend(rest.split('/')),
        }
    }
    let mut factor = 1.0;
    let mut dims = Dims::NONE;
    for (part, sign) in std::iter::once((num, 1)).chain(denominators.into_iter().map(|d| (d, -1))) {
        for f in part.split(|c: char| c.is_whitespace() || c == '*' || c == '·').filter(|f| !f.is_empty()) {
            if f == "1" {
                continue;
            }
            let split = f.find(|c: char| c == '^' || c == '-' || c.is_ascii_digit()).unwrap_or(f.len());
            let (symbol, power) = f.split_at(split);
            let power: i8 = match power.strip_prefix('^').unwrap_or(power) {
                "" => 1,
                p => match p.parse() {
                    Ok(p) => p,
                    Err(_) => return err(format!("`{f}` has a power that is not a whole number")),
                },
            };
            let Some(&(_, f_si, d)) = UNITS.iter().find(|(s, _, _)| *s == symbol) else {
                return err(format!("unknown unit `{symbol}`"));
            };
            factor *= f_si.powi(i32::from(power * sign));
            dims = dims.times(d, power * sign);
        }
    }
    Ok((factor, dims))
}

/// Celsius and Fahrenheit, which are offsets, not factors.
fn absolute_temperature(value: f64, unit: &str) -> Option<f64> {
    match unit {
        "C" | "°C" | "degC" => Some(value + 273.15),
        "F" | "°F" | "degF" => Some((value - 32.0) * 5.0 / 9.0 + 273.15),
        _ => None,
    }
}

/// Parses `"<number> [unit]"`.
pub fn parse_quantity(text: &str) -> Result<Quantity, UnitError> {
    let t = text.trim();
    let n = number_len(t);
    if n == 0 {
        return err(format!("`{text}` does not start with a number"));
    }
    let value: f64 = t[..n].parse().map_err(|_| UnitError(format!("`{}` is not a number", &t[..n])))?;
    let unit = t[n..].trim();
    if unit.is_empty() {
        return Ok(Quantity { value, dims: None });
    }
    if let Some(k) = absolute_temperature(value, unit) {
        return Ok(Quantity { value: k, dims: Some(Dims::TEMPERATURE) });
    }
    let (factor, dims) = parse_unit(unit).map_err(|e| UnitError(format!("in `{text}`: {e}")))?;
    Ok(Quantity { value: value * factor, dims: Some(dims) })
}

/// Parses `"(x y z) [unit]"`.
pub fn parse_vector(text: &str) -> Result<([f64; 3], Option<Dims>), UnitError> {
    let t = text.trim();
    let Some(inner_end) = t.find(')').filter(|_| t.starts_with('(')) else {
        return err(format!("`{text}` is not a vector like `(1 0 0) m/s`"));
    };
    let parts: Vec<&str> = t[1..inner_end].split([' ', ',', '\t']).filter(|s| !s.is_empty()).collect();
    let [x, y, z] = parts[..] else {
        return err(format!("`{text}` needs three components"));
    };
    let unit = t[inner_end + 1..].trim();
    let mut out = [0.0; 3];
    let mut found = None;
    for (slot, c) in out.iter_mut().zip([x, y, z]) {
        let q = parse_quantity(&format!("{c} {unit}"))?;
        *slot = q.value;
        found = q.dims;
    }
    Ok((out, found))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn si(text: &str) -> (f64, Option<Dims>) {
        let q = parse_quantity(text).unwrap_or_else(|e| panic!("{e}"));
        (q.value, q.dims)
    }

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * a.abs().max(b.abs())
    }

    #[test]
    fn plain_and_prefixed_units() {
        assert_eq!(si("40 m/s"), (40.0, Some(Dims::VELOCITY)));
        assert_eq!(si("40m/s"), (40.0, Some(Dims::VELOCITY)));
        assert_eq!(si("1 mm"), (1e-3, Some(Dims::LENGTH)));
        assert_eq!(si("1e-5"), (1e-5, None));
        assert_eq!(si("-2.5e+3 Pa"), (-2500.0, Some(Dims::PRESSURE)));
        assert_eq!(si(".5 m"), (0.5, Some(Dims::LENGTH)));
    }

    #[test]
    fn compound_units() {
        let (v, d) = si("10 l/min");
        assert!(close(v, 10e-3 / 60.0));
        assert_eq!(d, Some(Dims::VOLUME_FLOW));
        let (v, d) = si("2 m3/h");
        assert!(close(v, 2.0 / 3600.0));
        assert_eq!(d, Some(Dims::VOLUME_FLOW));
        assert_eq!(si("1.225 kg/m^3"), (1.225, Some(Dims::DENSITY)));
        assert_eq!(si("1.225 kg/m3"), (1.225, Some(Dims::DENSITY)));
        assert_eq!(si("1.81e-5 Pa s").1, Some(Dims::DYNAMIC_VISCOSITY));
        assert_eq!(si("1.81e-5 Pa*s").1, Some(Dims::DYNAMIC_VISCOSITY));
        assert_eq!(si("1.5e-5 m^2/s").1, Some(Dims::KINEMATIC_VISCOSITY));
        assert_eq!(si("0.0257 W/(m K)").1, Some(dims(1, 1, -3, -1)));
        assert_eq!(si("3 1/s").1, Some(Dims::FREQUENCY));
        assert_eq!(si("2 kg/s").1, Some(Dims::MASS_FLOW));
    }

    #[test]
    fn temperatures_rotation_and_percent() {
        assert_eq!(si("20 C"), (293.15, Some(Dims::TEMPERATURE)));
        assert!(close(si("68 °F").0, 293.15));
        assert_eq!(si("300 K"), (300.0, Some(Dims::TEMPERATURE)));
        let (v, d) = si("60 rpm");
        assert!(close(v, 2.0 * PI));
        assert_eq!(d, Some(Dims::FREQUENCY));
        assert!(close(si("5 %").0, 0.05));
    }

    #[test]
    fn mistakes_are_explained() {
        assert!(parse_quantity("fast").unwrap_err().0.contains("does not start with a number"));
        assert!(parse_quantity("40 mps").unwrap_err().0.contains("unknown unit `mps`"));
        let wrong = parse_quantity("40 m").unwrap().expect(Dims::VELOCITY, "40 m").unwrap_err();
        assert_eq!(wrong.0, "`40 m` is a length (m), but a velocity (m/s) is needed");
        assert_eq!(parse_quantity("7").unwrap().expect(Dims::VELOCITY, "7"), Ok(7.0));
    }

    #[test]
    fn vectors() {
        assert_eq!(parse_vector("(40 0 0) m/s").unwrap(), ([40.0, 0.0, 0.0], Some(Dims::VELOCITY)));
        assert_eq!(parse_vector("(1, 2, 3)").unwrap(), ([1.0, 2.0, 3.0], None));
        let (v, _) = parse_vector("(0 0 500) mm").unwrap();
        assert!(close(v[2], 0.5));
        assert!(parse_vector("(1 2) m").is_err());
        assert!(parse_vector("1 2 3").is_err());
    }

    #[test]
    fn si_unit_names() {
        assert_eq!(Dims::VELOCITY.si_unit(), "m/s");
        assert_eq!(Dims::DENSITY.si_unit(), "kg/m^3");
        assert_eq!(Dims::FREQUENCY.si_unit(), "1/s");
        assert_eq!(Dims::NONE.si_unit(), "1");
    }
}

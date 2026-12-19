// Written for solidcorex. Apache-2.0.
//! Stable JSON: keys sorted (a [`BTreeMap`]), floats in their shortest round-trip form, one
//! value per line when written as JSON Lines. Written by hand so the lab needs no serde.

use std::collections::BTreeMap;
use std::fmt::Write as _;

/// A JSON value.
#[derive(Debug, Clone, PartialEq)]
pub enum Json {
    /// `null`, also what a non-finite number is written as.
    Null,
    /// `true` or `false`.
    Bool(bool),
    /// A whole number.
    Int(i64),
    /// A number, written in its shortest round-trip form.
    Num(f64),
    /// A string.
    Str(String),
    /// A list.
    Arr(Vec<Json>),
    /// An object, its keys sorted.
    Obj(BTreeMap<String, Json>),
}

impl Json {
    /// An empty object.
    #[must_use]
    pub fn obj() -> Self {
        Self::Obj(BTreeMap::new())
    }

    /// This object with `key` set to `value` (a value that is not an object is returned as it
    /// is).
    #[must_use]
    pub fn with(mut self, key: &str, value: impl Into<Json>) -> Self {
        if let Self::Obj(m) = &mut self {
            m.insert(key.to_string(), value.into());
        }
        self
    }

    /// The value at `key` of an object.
    #[must_use]
    pub fn get(&self, key: &str) -> Option<&Json> {
        match self {
            Self::Obj(m) => m.get(key),
            _ => None,
        }
    }

    /// The value written on one line.
    #[must_use]
    pub fn line(&self) -> String {
        let mut out = String::new();
        self.write(&mut out);
        out
    }

    fn write(&self, out: &mut String) {
        match self {
            Self::Bool(b) => out.push_str(if *b { "true" } else { "false" }),
            Self::Int(i) => {
                let _ = write!(out, "{i}");
            }
            Self::Num(x) if x.is_finite() => {
                // `{:?}` is the shortest form that reads back to the same bits, and always
                // has a digit after a point or an exponent: valid JSON.
                let _ = write!(out, "{x:?}");
            }
            Self::Null | Self::Num(_) => out.push_str("null"),
            Self::Str(s) => quote(s, out),
            Self::Arr(list) => {
                out.push('[');
                for (i, v) in list.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    v.write(out);
                }
                out.push(']');
            }
            Self::Obj(m) => {
                out.push('{');
                for (i, (k, v)) in m.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    quote(k, out);
                    out.push(':');
                    v.write(out);
                }
                out.push('}');
            }
        }
    }
}

fn quote(s: &str, out: &mut String) {
    out.push('"');
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if u32::from(c) < 0x20 => {
                let _ = write!(out, "\\u{:04x}", u32::from(c));
            }
            c => out.push(c),
        }
    }
    out.push('"');
}

impl From<bool> for Json {
    fn from(b: bool) -> Self {
        Self::Bool(b)
    }
}

impl From<f64> for Json {
    fn from(x: f64) -> Self {
        Self::Num(x)
    }
}

impl From<usize> for Json {
    fn from(n: usize) -> Self {
        Self::Int(i64::try_from(n).unwrap_or(i64::MAX))
    }
}

impl From<u64> for Json {
    fn from(n: u64) -> Self {
        Self::Int(i64::try_from(n).unwrap_or(i64::MAX))
    }
}

impl From<i64> for Json {
    fn from(n: i64) -> Self {
        Self::Int(n)
    }
}

impl From<&str> for Json {
    fn from(s: &str) -> Self {
        Self::Str(s.to_string())
    }
}

impl From<String> for Json {
    fn from(s: String) -> Self {
        Self::Str(s)
    }
}

impl<T: Into<Json>> From<Option<T>> for Json {
    fn from(v: Option<T>) -> Self {
        v.map_or(Self::Null, Into::into)
    }
}

impl<T: Into<Json>> From<Vec<T>> for Json {
    fn from(v: Vec<T>) -> Self {
        Self::Arr(v.into_iter().map(Into::into).collect())
    }
}

impl From<BTreeMap<String, Json>> for Json {
    fn from(m: BTreeMap<String, Json>) -> Self {
        Self::Obj(m)
    }
}

#[cfg(test)]
mod tests {
    use super::Json;

    #[test]
    fn keys_sorted_and_floats_shortest() {
        let j = Json::obj()
            .with("b", 0.1)
            .with(
                "a",
                vec![Json::Num(1.0), Json::Num(1e-20), Json::Num(f64::NAN)],
            )
            .with("c", "q\"\n");
        assert_eq!(j.line(), r#"{"a":[1.0,1e-20,null],"b":0.1,"c":"q\"\n"}"#);
    }
}

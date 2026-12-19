// Written for solidcorex. Apache-2.0.
//! Stable JSON: keys sorted (a [`BTreeMap`]), floats in their shortest round-trip form, one
//! value per line when written as JSON Lines. Written by hand so the lab needs no serde; read
//! back by [`Json::parse`] (the viewer reads the pin comparison's lines with it).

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

    /// The number, an integer or not.
    #[must_use]
    pub fn num(&self) -> Option<f64> {
        match self {
            Self::Num(x) => Some(*x),
            #[allow(clippy::cast_precision_loss)] // counts and work, far below 2^53
            Self::Int(i) => Some(*i as f64),
            _ => None,
        }
    }

    /// The whole number, where it is one and not negative.
    #[must_use]
    pub fn count(&self) -> Option<usize> {
        match self {
            Self::Int(i) => usize::try_from(*i).ok(),
            _ => None,
        }
    }

    /// The string.
    #[must_use]
    pub fn text(&self) -> Option<&str> {
        match self {
            Self::Str(s) => Some(s),
            _ => None,
        }
    }

    /// The boolean.
    #[must_use]
    pub const fn boolean(&self) -> Option<bool> {
        match self {
            Self::Bool(b) => Some(*b),
            _ => None,
        }
    }

    /// The list's items (none for anything else).
    #[must_use]
    pub fn items(&self) -> &[Self] {
        match self {
            Self::Arr(a) => a,
            _ => &[],
        }
    }

    /// Reads one JSON value, the whole of `text` but surrounding white space. A number with
    /// no point or exponent that fits an `i64` is [`Json::Int`], any other [`Json::Num`]
    /// (read to the same bits [`Json::line`] wrote).
    ///
    /// # Errors
    ///
    /// The byte offset where `text` stops being JSON.
    pub fn parse(text: &str) -> Result<Self, usize> {
        let mut r = Reader {
            bytes: text.as_bytes(),
            at: 0,
            depth: 0,
        };
        let v = r.value()?;
        r.space();
        if r.at == r.bytes.len() {
            Ok(v)
        } else {
            Err(r.at)
        }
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

/// The deepest nesting [`Json::parse`] reads (the lab's lines nest a few levels).
const MAX_DEPTH: usize = 64;

struct Reader<'a> {
    bytes: &'a [u8],
    at: usize,
    depth: usize,
}

impl Reader<'_> {
    fn space(&mut self) {
        while self
            .bytes
            .get(self.at)
            .is_some_and(|b| matches!(b, b' ' | b'\t' | b'\n' | b'\r'))
        {
            self.at += 1;
        }
    }

    fn eat(&mut self, word: &[u8]) -> Result<(), usize> {
        if self.bytes.get(self.at..self.at + word.len()) == Some(word) {
            self.at += word.len();
            Ok(())
        } else {
            Err(self.at)
        }
    }

    fn value(&mut self) -> Result<Json, usize> {
        self.space();
        match self.bytes.get(self.at) {
            Some(b'n') => self.eat(b"null").map(|()| Json::Null),
            Some(b't') => self.eat(b"true").map(|()| Json::Bool(true)),
            Some(b'f') => self.eat(b"false").map(|()| Json::Bool(false)),
            Some(b'"') => self.string().map(Json::Str),
            Some(b'[') => self.nested(|r| {
                let mut list = Vec::new();
                r.at += 1;
                r.space();
                if r.bytes.get(r.at) == Some(&b']') {
                    r.at += 1;
                    return Ok(Json::Arr(list));
                }
                loop {
                    list.push(r.value()?);
                    r.space();
                    match r.bytes.get(r.at) {
                        Some(b',') => r.at += 1,
                        Some(b']') => {
                            r.at += 1;
                            return Ok(Json::Arr(list));
                        }
                        _ => return Err(r.at),
                    }
                }
            }),
            Some(b'{') => self.nested(|r| {
                let mut map = BTreeMap::new();
                r.at += 1;
                r.space();
                if r.bytes.get(r.at) == Some(&b'}') {
                    r.at += 1;
                    return Ok(Json::Obj(map));
                }
                loop {
                    r.space();
                    if r.bytes.get(r.at) != Some(&b'"') {
                        return Err(r.at);
                    }
                    let k = r.string()?;
                    r.space();
                    r.eat(b":")?;
                    let v = r.value()?;
                    map.insert(k, v);
                    r.space();
                    match r.bytes.get(r.at) {
                        Some(b',') => r.at += 1,
                        Some(b'}') => {
                            r.at += 1;
                            return Ok(Json::Obj(map));
                        }
                        _ => return Err(r.at),
                    }
                }
            }),
            Some(b'-' | b'0'..=b'9') => self.number(),
            _ => Err(self.at),
        }
    }

    fn nested(
        &mut self,
        read: impl FnOnce(&mut Self) -> Result<Json, usize>,
    ) -> Result<Json, usize> {
        if self.depth >= MAX_DEPTH {
            return Err(self.at);
        }
        self.depth += 1;
        let v = read(self);
        self.depth -= 1;
        v
    }

    fn number(&mut self) -> Result<Json, usize> {
        let start = self.at;
        let mut whole = true;
        while let Some(b) = self.bytes.get(self.at) {
            match b {
                b'0'..=b'9' | b'-' | b'+' => {}
                b'.' | b'e' | b'E' => whole = false,
                _ => break,
            }
            self.at += 1;
        }
        let t =
            std::str::from_utf8(self.bytes.get(start..self.at).ok_or(start)?).map_err(|_| start)?;
        if whole && let Ok(i) = t.parse::<i64>() {
            return Ok(Json::Int(i));
        }
        t.parse::<f64>()
            .ok()
            .filter(|x| x.is_finite())
            .map(Json::Num)
            .ok_or(start)
    }

    fn hex4(&mut self) -> Result<u32, usize> {
        let h = self.bytes.get(self.at..self.at + 4).ok_or(self.at)?;
        let v = std::str::from_utf8(h)
            .ok()
            .and_then(|h| u32::from_str_radix(h, 16).ok())
            .ok_or(self.at)?;
        self.at += 4;
        Ok(v)
    }

    fn string(&mut self) -> Result<String, usize> {
        self.at += 1;
        let mut out = Vec::new();
        loop {
            let b = *self.bytes.get(self.at).ok_or(self.at)?;
            self.at += 1;
            match b {
                b'"' => return String::from_utf8(out).map_err(|_| self.at),
                b'\\' => {
                    let e = *self.bytes.get(self.at).ok_or(self.at)?;
                    self.at += 1;
                    let c = match e {
                        b'"' => '"',
                        b'\\' => '\\',
                        b'/' => '/',
                        b'n' => '\n',
                        b'r' => '\r',
                        b't' => '\t',
                        b'b' => '\u{8}',
                        b'f' => '\u{c}',
                        b'u' => {
                            let hi = self.hex4()?;
                            let code = if (0xd800..0xdc00).contains(&hi) {
                                self.eat(b"\\u")?;
                                let lo = self.hex4()?;
                                if !(0xdc00..0xe000).contains(&lo) {
                                    return Err(self.at);
                                }
                                0x10000 + ((hi - 0xd800) << 10) + (lo - 0xdc00)
                            } else {
                                hi
                            };
                            char::from_u32(code).ok_or(self.at)?
                        }
                        _ => return Err(self.at - 1),
                    };
                    let mut buf = [0; 4];
                    out.extend_from_slice(c.encode_utf8(&mut buf).as_bytes());
                }
                b if b < 0x20 => return Err(self.at - 1),
                b => out.push(b),
            }
        }
    }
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

    #[test]
    fn a_written_line_reads_back_the_same() {
        let j = Json::obj()
            .with("x", 0.1 + 0.2)
            .with("tiny", 5e-324)
            .with("n", 42_u64)
            .with("neg", -7_i64)
            .with(
                "list",
                vec![Json::Bool(true), Json::Null, Json::Arr(vec![])],
            )
            .with("o", Json::obj())
            .with(
                "s",
                "tab\t quote\" back\\ \u{1} snow \u{2603} clef \u{1d11e}",
            );
        let back = Json::parse(&j.line()).expect("reads");
        assert_eq!(back, j);
        assert_eq!(back.get("x").and_then(Json::num), Some(0.1 + 0.2));
        assert_eq!(back.get("n").and_then(Json::count), Some(42));
    }

    #[test]
    fn json_from_elsewhere_reads_and_bad_json_is_refused_where_it_breaks() {
        let j = Json::parse(" {\"a\" : [1 , 2.5e3, \"\\u00e9\\ud834\\udd1e\"] } ").expect("reads");
        assert_eq!(
            j.get("a").map(Json::items),
            Some(
                &[
                    Json::Int(1),
                    Json::Num(2500.0),
                    Json::Str("\u{e9}\u{1d11e}".to_string())
                ][..]
            )
        );
        assert_eq!(Json::parse("[1,]"), Err(3));
        assert_eq!(Json::parse("{\"a\":1} x"), Err(8));
        assert_eq!(Json::parse("\"open"), Err(5));
        assert_eq!(Json::parse(&"[".repeat(100)), Err(64));
    }
}

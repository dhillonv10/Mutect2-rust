//! A small JSON reader and writer helper: enough for callset.json, vidmap.json and the array metadata files.

#[derive(Debug, Clone, PartialEq)]
pub enum Json {
    Null,
    Bool(bool),
    /// the literal text of the number
    Num(String),
    Str(String),
    Arr(Vec<Json>),
    Obj(Vec<(String, Json)>),
}

impl Json {
    pub fn get(&self, key: &str) -> Option<&Json> {
        match self {
            Json::Obj(v) => v.iter().find(|(k, _)| k == key).map(|(_, j)| j),
            _ => None,
        }
    }
    pub fn arr(&self) -> &[Json] {
        match self {
            Json::Arr(v) => v,
            _ => &[],
        }
    }
    pub fn str(&self) -> Option<&str> {
        match self {
            Json::Str(s) | Json::Num(s) => Some(s),
            _ => None,
        }
    }
    /// protobuf JSON writes 64-bit integers as strings and 32-bit ones as numbers
    pub fn i64(&self) -> Option<i64> {
        self.str().and_then(|s| s.parse().ok())
    }
    pub fn bool(&self) -> Option<bool> {
        match self {
            Json::Bool(b) => Some(*b),
            _ => None,
        }
    }
}

pub fn parse(text: &str) -> Result<Json, String> {
    let b = text.as_bytes();
    let mut p = 0usize;
    let v = value(b, &mut p)?;
    ws(b, &mut p);
    if p != b.len() {
        return Err(format!("JSON: trailing data at byte {p}"));
    }
    Ok(v)
}

fn ws(b: &[u8], p: &mut usize) {
    while *p < b.len() && matches!(b[*p], b' ' | b'\t' | b'\n' | b'\r') {
        *p += 1;
    }
}

fn value(b: &[u8], p: &mut usize) -> Result<Json, String> {
    ws(b, p);
    match b.get(*p) {
        None => Err("JSON: unexpected end".into()),
        Some(b'{') => {
            *p += 1;
            let mut v = Vec::new();
            loop {
                ws(b, p);
                if b.get(*p) == Some(&b'}') {
                    *p += 1;
                    break;
                }
                if !v.is_empty() {
                    if b.get(*p) != Some(&b',') {
                        return Err(format!("JSON: expected ',' at byte {p}"));
                    }
                    *p += 1;
                    ws(b, p);
                }
                let k = match value(b, p)? {
                    Json::Str(s) => s,
                    _ => return Err(format!("JSON: expected a key at byte {p}")),
                };
                ws(b, p);
                if b.get(*p) != Some(&b':') {
                    return Err(format!("JSON: expected ':' at byte {p}"));
                }
                *p += 1;
                v.push((k, value(b, p)?));
            }
            Ok(Json::Obj(v))
        }
        Some(b'[') => {
            *p += 1;
            let mut v = Vec::new();
            loop {
                ws(b, p);
                if b.get(*p) == Some(&b']') {
                    *p += 1;
                    break;
                }
                if !v.is_empty() {
                    if b.get(*p) != Some(&b',') {
                        return Err(format!("JSON: expected ',' at byte {p}"));
                    }
                    *p += 1;
                }
                v.push(value(b, p)?);
            }
            Ok(Json::Arr(v))
        }
        Some(b'"') => {
            *p += 1;
            let mut s: Vec<u8> = Vec::new();
            loop {
                match b.get(*p) {
                    None => return Err("JSON: unterminated string".into()),
                    Some(b'"') => {
                        *p += 1;
                        break;
                    }
                    Some(b'\\') => {
                        let c = *b.get(*p + 1).ok_or("JSON: bad escape")?;
                        *p += 2;
                        match c {
                            b'n' => s.push(b'\n'),
                            b't' => s.push(b'\t'),
                            b'r' => s.push(b'\r'),
                            b'b' => s.push(8),
                            b'f' => s.push(12),
                            b'u' => {
                                let h = std::str::from_utf8(b.get(*p..*p + 4).ok_or("JSON: bad \\u escape")?).map_err(|e| e.to_string())?;
                                let cp = u32::from_str_radix(h, 16).map_err(|e| e.to_string())?;
                                *p += 4;
                                let mut buf = [0u8; 4];
                                s.extend_from_slice(char::from_u32(cp).unwrap_or('\u{fffd}').encode_utf8(&mut buf).as_bytes());
                            }
                            other => s.push(other),
                        }
                    }
                    Some(&c) => {
                        s.push(c);
                        *p += 1;
                    }
                }
            }
            Ok(Json::Str(String::from_utf8_lossy(&s).into_owned()))
        }
        Some(b't') if b[*p..].starts_with(b"true") => {
            *p += 4;
            Ok(Json::Bool(true))
        }
        Some(b'f') if b[*p..].starts_with(b"false") => {
            *p += 5;
            Ok(Json::Bool(false))
        }
        Some(b'n') if b[*p..].starts_with(b"null") => {
            *p += 4;
            Ok(Json::Null)
        }
        Some(_) => {
            let s = *p;
            while *p < b.len() && matches!(b[*p], b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E') {
                *p += 1;
            }
            if s == *p {
                return Err(format!("JSON: unexpected character at byte {s}"));
            }
            Ok(Json::Num(String::from_utf8_lossy(&b[s..*p]).into_owned()))
        }
    }
}

/// Escapes a string the way protobuf's JsonFormat does for the characters that occur in sample and field names.
pub fn quote(s: &str) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    o.push('"');
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '\n' => o.push_str("\\n"),
            '\t' => o.push_str("\\t"),
            '\r' => o.push_str("\\r"),
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

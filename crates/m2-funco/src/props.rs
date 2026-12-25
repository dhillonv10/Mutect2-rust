//! `java.util.Properties.load(InputStream)`: ISO-8859-1 text, `#` / `!` comments, `=` / `:` / white space
//! separators, backslash escapes and line continuations.

use std::collections::HashMap;
use std::path::Path;

#[derive(Clone, Debug, Default)]
pub struct Properties {
    map: HashMap<String, String>,
}

impl Properties {
    pub fn load(path: &Path) -> std::io::Result<Properties> {
        let bytes = std::fs::read(path)?;
        // ISO-8859-1: every byte is the code point
        let text: Vec<char> = bytes.iter().map(|&b| b as char).collect();
        Ok(Self::parse(&text))
    }

    pub fn get(&self, key: &str) -> Option<&str> {
        self.map.get(key).map(|s| s.as_str())
    }

    pub fn contains_key(&self, key: &str) -> bool {
        self.map.contains_key(key)
    }

    fn parse(text: &[char]) -> Properties {
        // natural lines
        let mut lines: Vec<Vec<char>> = Vec::new();
        let mut cur = Vec::new();
        let mut i = 0;
        while i < text.len() {
            let c = text[i];
            if c == '\n' || c == '\r' {
                if c == '\r' && i + 1 < text.len() && text[i + 1] == '\n' {
                    i += 1;
                }
                lines.push(std::mem::take(&mut cur));
            } else {
                cur.push(c);
            }
            i += 1;
        }
        if !cur.is_empty() {
            lines.push(cur);
        }
        let is_ws = |c: char| c == ' ' || c == '\t' || c == '\x0c';
        let mut map = HashMap::new();
        let mut li = 0;
        while li < lines.len() {
            // a logical line: leading white space dropped; continuation while the line ends with an odd number of backslashes
            let mut logical: Vec<char> = Vec::new();
            let mut first = true;
            let mut is_comment = false;
            loop {
                let line = &lines[li];
                li += 1;
                let start = line.iter().position(|&c| !is_ws(c)).unwrap_or(line.len());
                let body = &line[start..];
                if first {
                    if body.is_empty() {
                        break;
                    }
                    if body[0] == '#' || body[0] == '!' {
                        is_comment = true;
                        break;
                    }
                }
                first = false;
                let trailing = body.iter().rev().take_while(|&&c| c == '\\').count();
                if trailing % 2 == 1 {
                    logical.extend_from_slice(&body[..body.len() - 1]);
                    if li >= lines.len() {
                        break;
                    }
                } else {
                    logical.extend_from_slice(body);
                    break;
                }
            }
            if is_comment || logical.is_empty() {
                continue;
            }
            // key
            let mut k = 0;
            let mut has_sep = false;
            let mut backslash = false;
            while k < logical.len() {
                let c = logical[k];
                if (c == '=' || c == ':') && !backslash {
                    has_sep = true;
                    break;
                }
                if is_ws(c) && !backslash {
                    break;
                }
                backslash = c == '\\' && !backslash;
                k += 1;
            }
            let mut v = if k < logical.len() { k + 1 } else { k };
            if k < logical.len() && !has_sep {
                // white space ended the key: skip white space, then one optional separator
                v = k;
            }
            while v < logical.len() {
                let c = logical[v];
                if !is_ws(c) {
                    if !has_sep && (c == '=' || c == ':') {
                        has_sep = true;
                    } else {
                        break;
                    }
                }
                v += 1;
            }
            map.insert(Self::unescape(&logical[..k]), Self::unescape(&logical[v..]));
        }
        Properties { map }
    }

    fn unescape(s: &[char]) -> String {
        let mut out = String::with_capacity(s.len());
        let mut i = 0;
        while i < s.len() {
            let c = s[i];
            i += 1;
            if c != '\\' || i >= s.len() {
                if c != '\\' {
                    out.push(c);
                }
                continue;
            }
            let e = s[i];
            i += 1;
            match e {
                'u' => {
                    let hex: String = s[i..(i + 4).min(s.len())].iter().collect();
                    i = (i + 4).min(s.len());
                    if let Some(ch) = u32::from_str_radix(&hex, 16).ok().and_then(char::from_u32) {
                        out.push(ch);
                    }
                }
                't' => out.push('\t'),
                'r' => out.push('\r'),
                'n' => out.push('\n'),
                'f' => out.push('\x0c'),
                other => out.push(other),
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn java_properties() {
        let text: Vec<char> = "# c\nname = Gencode\nversion=19\nxsv_delimiter = \\t\nempty =\nsp = a b \n  ! x\nk:v\nlong = a\\\n   b\n".chars().collect();
        let p = Properties::parse(&text);
        assert_eq!(p.get("name"), Some("Gencode"));
        assert_eq!(p.get("version"), Some("19"));
        assert_eq!(p.get("xsv_delimiter"), Some("\t"));
        assert_eq!(p.get("empty"), Some(""));
        assert_eq!(p.get("sp"), Some("a b "));
        assert_eq!(p.get("k"), Some("v"));
        assert_eq!(p.get("long"), Some("ab"));
        assert!(!p.contains_key("x"));
    }
}

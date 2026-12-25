//! A read-only reader of the SQLite 3 file format, as much of it as the COSMIC data source needs: the schema
//! table, a rowid table, and an index on its first column for the lookup `WHERE "column" == 'text'`.
//! Rows come back in rowid order, the order in which SQLite returns them for that query with or without the index.

use crate::{FErr, FRes};
use std::collections::HashMap;
use std::fs::File;
use std::os::unix::fs::FileExt;
use std::path::Path;
use std::rc::Rc;

#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    Null,
    Int(i64),
    Real(f64),
    Text(Vec<u8>),
    Blob(Vec<u8>),
}

impl Value {
    /// `ResultSet.getString`
    pub fn string(&self) -> Option<String> {
        match self {
            Value::Null => None,
            Value::Int(i) => Some(i.to_string()),
            Value::Real(r) => Some(crate::funcotation::java_double(*r)),
            Value::Text(b) | Value::Blob(b) => Some(String::from_utf8_lossy(b).to_string()),
        }
    }
}

fn bad(what: &str) -> FErr {
    FErr::Fatal(format!("SQLite database: {what}"))
}

fn varint(b: &[u8], at: &mut usize) -> FRes<i64> {
    let mut v: u64 = 0;
    for i in 0..9 {
        let c = *b.get(*at).ok_or_else(|| bad("truncated varint"))?;
        *at += 1;
        if i == 8 {
            return Ok(((v << 8) | c as u64) as i64);
        }
        v = (v << 7) | (c & 0x7f) as u64;
        if c & 0x80 == 0 {
            break;
        }
    }
    Ok(v as i64)
}

fn decode_record(p: &[u8]) -> FRes<Vec<Value>> {
    let mut at = 0;
    let header = varint(p, &mut at)? as usize;
    if header > p.len() {
        return Err(bad("record header beyond its payload"));
    }
    let mut types = Vec::new();
    while at < header {
        types.push(varint(p, &mut at)?);
    }
    let mut pos = header;
    let mut out = Vec::with_capacity(types.len());
    for t in types {
        let (len, kind) = match t {
            0 => (0, 0),
            1 => (1, 1),
            2 => (2, 1),
            3 => (3, 1),
            4 => (4, 1),
            5 => (6, 1),
            6 => (8, 1),
            7 => (8, 2),
            8 => (0, 3),
            9 => (0, 4),
            10 | 11 => return Err(bad("reserved serial type")),
            t if t % 2 == 0 => (((t - 12) / 2) as usize, 5),
            t => (((t - 13) / 2) as usize, 6),
        };
        let b = p.get(pos..pos + len).ok_or_else(|| bad("record value beyond its payload"))?;
        pos += len;
        out.push(match kind {
            0 => Value::Null,
            1 => {
                let mut v: i64 = if b[0] & 0x80 != 0 { -1 } else { 0 };
                for &c in b {
                    v = (v << 8) | c as i64;
                }
                Value::Int(v)
            }
            2 => Value::Real(f64::from_be_bytes(b.try_into().unwrap())),
            3 => Value::Int(0),
            4 => Value::Int(1),
            5 => Value::Blob(b.to_vec()),
            _ => Value::Text(b.to_vec()),
        });
    }
    Ok(out)
}

pub struct Db {
    file: File,
    page_size: usize,
    usable: usize,
    pages: u64,
    cache: HashMap<u32, Rc<Vec<u8>>>,
}

pub struct Table {
    pub columns: Vec<String>,
    root: u32,
    /// (root page, index of the column) of the indexes on one leading column in the default order
    indexes: Vec<(u32, usize)>,
}

/// The identifier at the start of `s` (quoted in any of SQLite's four ways, or a bare word) and the rest.
fn identifier(s: &str) -> Option<(String, &str)> {
    let s = s.trim_start();
    let first = s.chars().next()?;
    let close = match first {
        '"' => '"',
        '`' => '`',
        '\'' => '\'',
        '[' => ']',
        _ => {
            let end = s.find(|c: char| !(c.is_alphanumeric() || c == '_' || c == '$')).unwrap_or(s.len());
            return if end == 0 { None } else { Some((s[..end].to_string(), &s[end..])) };
        }
    };
    let mut name = String::new();
    let mut it = s[1..].char_indices().peekable();
    while let Some((i, c)) = it.next() {
        if c == close {
            if close != ']' && it.peek().is_some_and(|(_, n)| *n == close) {
                name.push(c);
                it.next();
                continue;
            }
            return Some((name, &s[1 + i + c.len_utf8()..]));
        }
        name.push(c);
    }
    None
}

/// The parts of the parenthesised list that starts at the first `(` of `sql`, split at its top-level commas.
fn list_items(sql: &str) -> Vec<String> {
    let Some(open) = sql.find('(') else { return Vec::new() };
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut depth = 0;
    let mut quote: Option<char> = None;
    for c in sql[open + 1..].chars() {
        if let Some(q) = quote {
            if c == q {
                quote = None;
            }
            cur.push(c);
            continue;
        }
        match c {
            '"' | '`' | '\'' => quote = Some(c),
            '[' => quote = Some(']'),
            '(' => depth += 1,
            ')' if depth == 0 => {
                out.push(cur);
                return out;
            }
            ')' => depth -= 1,
            ',' if depth == 0 => {
                out.push(std::mem::take(&mut cur));
                continue;
            }
            _ => {}
        }
        cur.push(c);
    }
    out.push(cur);
    out
}

impl Db {
    pub fn open(path: &Path) -> FRes<Db> {
        let file = File::open(path).map_err(|e| FErr::Fatal(format!("A USER ERROR has occurred: Unable to open SQLite DB for COSMIC at: {}: {e}", path.display())))?;
        let mut h = [0u8; 100];
        file.read_exact_at(&mut h, 0).map_err(|_| bad("shorter than its header"))?;
        if &h[..16] != b"SQLite format 3\0" {
            return Err(bad("not an SQLite 3 file"));
        }
        let page_size = match u16::from_be_bytes([h[16], h[17]]) {
            1 => 65536,
            n => n as usize,
        };
        if page_size < 512 || !page_size.is_power_of_two() {
            return Err(bad("invalid page size"));
        }
        if u32::from_be_bytes([h[56], h[57], h[58], h[59]]) > 1 {
            return Err(bad("text encodings other than UTF-8 are not supported"));
        }
        let pages = file.metadata().map(|m| m.len()).unwrap_or(0) / page_size as u64;
        Ok(Db { file, page_size, usable: page_size - h[20] as usize, pages, cache: HashMap::new() })
    }

    fn page(&mut self, n: u32) -> FRes<Rc<Vec<u8>>> {
        if let Some(p) = self.cache.get(&n) {
            return Ok(p.clone());
        }
        if n == 0 || n as u64 > self.pages {
            return Err(bad("page number out of range"));
        }
        let mut buf = vec![0u8; self.page_size];
        self.file.read_exact_at(&mut buf, (n as u64 - 1) * self.page_size as u64).map_err(|e| bad(&format!("cannot read page {n}: {e}")))?;
        if self.cache.len() >= 8192 {
            self.cache.clear();
        }
        let p = Rc::new(buf);
        self.cache.insert(n, p.clone());
        Ok(p)
    }

    /// The payload of the cell whose payload-size varint has just been read: its local part at `at`, and the
    /// overflow pages.
    fn payload(&mut self, page: &[u8], at: usize, size: usize, index: bool) -> FRes<Vec<u8>> {
        let u = self.usable;
        let x = if index { (u - 12) * 64 / 255 - 23 } else { u - 35 };
        let m = (u - 12) * 32 / 255 - 23;
        if size <= x {
            return Ok(page.get(at..at + size).ok_or_else(|| bad("cell beyond its page"))?.to_vec());
        }
        let k = m + (size - m) % (u - 4);
        let local = if k <= x { k } else { m };
        let mut out = page.get(at..at + local).ok_or_else(|| bad("cell beyond its page"))?.to_vec();
        let mut next = u32::from_be_bytes(page.get(at + local..at + local + 4).ok_or_else(|| bad("cell beyond its page"))?.try_into().unwrap());
        while out.len() < size {
            if next == 0 {
                return Err(bad("overflow chain ends early"));
            }
            let p = self.page(next)?;
            next = u32::from_be_bytes(p[..4].try_into().unwrap());
            let take = (size - out.len()).min(u - 4);
            out.extend_from_slice(&p[4..4 + take]);
        }
        Ok(out)
    }

    /// (page type, cell offsets, right-most child of an interior page)
    fn btree_header(page: &[u8], n: u32) -> FRes<(u8, Vec<usize>, u32)> {
        let h = if n == 1 { 100 } else { 0 };
        let kind = page[h];
        let cells = u16::from_be_bytes([page[h + 3], page[h + 4]]) as usize;
        let (ptrs, right) = match kind {
            2 | 5 => (h + 12, u32::from_be_bytes(page[h + 8..h + 12].try_into().unwrap())),
            10 | 13 => (h + 8, 0),
            _ => return Err(bad("not a b-tree page")),
        };
        let mut offsets = Vec::with_capacity(cells);
        for i in 0..cells {
            let o = page.get(ptrs + 2 * i..ptrs + 2 * i + 2).ok_or_else(|| bad("cell pointers beyond their page"))?;
            offsets.push(u16::from_be_bytes([o[0], o[1]]) as usize);
        }
        Ok((kind, offsets, right))
    }

    /// Every row of the table b-tree at `root`, in rowid order.
    fn scan(&mut self, root: u32, depth: u32, visit: &mut dyn FnMut(i64, Vec<Value>) -> FRes<()>) -> FRes<()> {
        if depth > 64 {
            return Err(bad("b-tree too deep"));
        }
        let page = self.page(root)?;
        let (kind, offsets, right) = Db::btree_header(&page, root)?;
        match kind {
            13 => {
                for o in offsets {
                    let mut at = o;
                    let size = varint(&page, &mut at)? as usize;
                    let rowid = varint(&page, &mut at)?;
                    let payload = self.payload(&page, at, size, false)?;
                    visit(rowid, decode_record(&payload)?)?;
                }
            }
            5 => {
                for o in offsets {
                    let child = u32::from_be_bytes(page.get(o..o + 4).ok_or_else(|| bad("cell beyond its page"))?.try_into().unwrap());
                    self.scan(child, depth + 1, visit)?;
                }
                self.scan(right, depth + 1, visit)?;
            }
            _ => return Err(bad("not a table b-tree (WITHOUT ROWID tables are not supported)")),
        }
        Ok(())
    }

    fn row(&mut self, root: u32, rowid: i64) -> FRes<Option<Vec<Value>>> {
        let mut n = root;
        for _ in 0..64 {
            let page = self.page(n)?;
            let (kind, offsets, right) = Db::btree_header(&page, n)?;
            match kind {
                13 => {
                    for o in offsets {
                        let mut at = o;
                        let size = varint(&page, &mut at)? as usize;
                        if varint(&page, &mut at)? == rowid {
                            let payload = self.payload(&page, at, size, false)?;
                            return Ok(Some(decode_record(&payload)?));
                        }
                    }
                    return Ok(None);
                }
                5 => {
                    let mut next = right;
                    for o in offsets {
                        let mut at = o + 4;
                        if rowid <= varint(&page, &mut at)? {
                            next = u32::from_be_bytes(page[o..o + 4].try_into().unwrap());
                            break;
                        }
                    }
                    n = next;
                }
                _ => return Err(bad("not a table b-tree")),
            }
        }
        Err(bad("b-tree too deep"))
    }

    /// The rowids of the index entries whose first column is the text `key`, in index order (by rowid).
    fn index_lookup(&mut self, root: u32, key: &[u8], depth: u32, out: &mut Vec<i64>) -> FRes<bool> {
        use std::cmp::Ordering;
        if depth > 64 {
            return Err(bad("b-tree too deep"));
        }
        let page = self.page(root)?;
        let (kind, offsets, right) = Db::btree_header(&page, root)?;
        if kind != 2 && kind != 10 {
            return Err(bad("not an index b-tree"));
        }
        for o in offsets {
            let mut at = o;
            let child = if kind == 2 {
                at += 4;
                u32::from_be_bytes(page.get(o..o + 4).ok_or_else(|| bad("cell beyond its page"))?.try_into().unwrap())
            } else {
                0
            };
            let size = varint(&page, &mut at)? as usize;
            let record = decode_record(&self.payload(&page, at, size, true)?)?;
            // NULL and numbers sort before text, blobs after
            let ord = match record.first() {
                Some(Value::Text(t)) => t.as_slice().cmp(key),
                Some(Value::Blob(_)) => Ordering::Greater,
                _ => Ordering::Less,
            };
            if ord != Ordering::Less && kind == 2 && !self.index_lookup(child, key, depth + 1, out)? {
                return Ok(false);
            }
            match ord {
                Ordering::Equal => match record.last() {
                    Some(Value::Int(rowid)) => out.push(*rowid),
                    _ => return Err(bad("index entry without a rowid")),
                },
                Ordering::Greater => return Ok(false),
                Ordering::Less => {}
            }
        }
        if kind == 2 {
            return self.index_lookup(right, key, depth + 1, out);
        }
        Ok(true)
    }

    /// The table `name` of the schema, with its columns and usable indexes.
    pub fn table(&mut self, name: &str) -> FRes<Option<Table>> {
        let mut schema: Vec<Vec<Value>> = Vec::new();
        self.scan(1, 0, &mut |_, r| {
            schema.push(r);
            Ok(())
        })?;
        let text = |v: Option<&Value>| v.and_then(|v| v.string()).unwrap_or_default();
        let Some(t) = schema.iter().find(|r| text(r.first()) == "table" && text(r.get(1)).eq_ignore_ascii_case(name)) else { return Ok(None) };
        let sql = text(t.get(4));
        if sql.to_ascii_uppercase().contains("WITHOUT ROWID") {
            return Err(bad("WITHOUT ROWID tables are not supported"));
        }
        let constraint = ["PRIMARY", "UNIQUE", "CHECK", "FOREIGN", "CONSTRAINT"];
        let columns: Vec<String> = list_items(&sql).iter().filter_map(|d| identifier(d)).filter(|(n, rest)| !(constraint.contains(&n.to_ascii_uppercase().as_str()) && !rest.trim_start().is_empty())).map(|(n, _)| n).collect();
        let root = match t.get(3) {
            Some(Value::Int(n)) => *n as u32,
            _ => return Err(bad("table without a root page")),
        };
        let mut indexes = Vec::new();
        for r in schema.iter().filter(|r| text(r.first()) == "index" && text(r.get(2)).eq_ignore_ascii_case(name)) {
            let sql = text(r.get(4));
            let upper = sql.to_ascii_uppercase();
            let items = list_items(&sql);
            let Some(first) = items.first() else { continue };
            let Some((col, rest)) = identifier(first) else { continue };
            // only plain indexes: binary collation, ascending, not partial
            if !rest.trim().is_empty() || upper[upper.rfind(')').unwrap_or(0)..].contains("WHERE") {
                continue;
            }
            if let (Some(c), Some(Value::Int(n))) = (columns.iter().position(|x| x.eq_ignore_ascii_case(&col)), r.get(3)) {
                indexes.push((*n as u32, c));
            }
        }
        Ok(Some(Table { columns, root, indexes }))
    }

    /// `SELECT * FROM table WHERE "column" == "key"`: the rows, in rowid order. As in SQLite, a double-quoted
    /// `key` that is the name of a column of the table is that column, not a string.
    pub fn select_eq(&mut self, table: &Table, column: usize, key: &str) -> FRes<Vec<Vec<Value>>> {
        let n = table.columns.len();
        let pad = |mut r: Vec<Value>| {
            r.resize(n.max(r.len()), Value::Null);
            r
        };
        if ["rowid", "oid", "_rowid_"].iter().any(|a| key.eq_ignore_ascii_case(a)) && !table.columns.iter().any(|c| c.eq_ignore_ascii_case(key)) {
            return Ok(Vec::new());
        }
        let mut out = Vec::new();
        if let Some(other) = table.columns.iter().position(|c| c.eq_ignore_ascii_case(key)) {
            self.scan(table.root, 0, &mut |_, r| {
                let r = pad(r);
                if r[column] != Value::Null && r[column] == r[other] {
                    out.push(r);
                }
                Ok(())
            })?;
            return Ok(out);
        }
        if let Some((root, _)) = table.indexes.iter().find(|(_, c)| *c == column) {
            let mut rowids = Vec::new();
            self.index_lookup(*root, key.as_bytes(), 0, &mut rowids)?;
            for id in rowids {
                if let Some(r) = self.row(table.root, id)? {
                    out.push(pad(r));
                }
            }
            return Ok(out);
        }
        self.scan(table.root, 0, &mut |_, r| {
            let r = pad(r);
            if matches!(&r[column], Value::Text(t) if t.as_slice() == key.as_bytes()) {
                out.push(r);
            }
            Ok(())
        })?;
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn identifiers_and_lists() {
        assert_eq!(identifier(" \"Gene name\" TEXT").unwrap(), ("Gene name".to_string(), " TEXT"));
        assert_eq!(identifier("[a b] INT").unwrap().0, "a b");
        assert_eq!(identifier("age,").unwrap(), ("age".to_string(), ","));
        let items = list_items("CREATE TABLE t(\n \"a,b\" TEXT, c DECIMAL(10,2), PRIMARY KEY (c))");
        assert_eq!(items.len(), 3);
        assert_eq!(identifier(&items[0]).unwrap().0, "a,b");
    }

    #[test]
    fn varints_and_records() {
        let mut at = 0;
        assert_eq!(varint(&[0x81, 0x00], &mut at).unwrap(), 128);
        // header of 4 bytes: NULL, 1-byte integer, text of 2 bytes
        let r = decode_record(&[4, 0, 1, 17, 0xff, b'h', b'i']).unwrap();
        assert_eq!(r, vec![Value::Null, Value::Int(-1), Value::Text(b"hi".to_vec())]);
    }
}

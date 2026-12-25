//! The on-disk format of the TileDB fork GenomicsDB 1.5 uses (sparse arrays, one directory per fragment).
//!
//! An array directory holds `__array_schema.tdb` and one directory per fragment.  A fragment holds, for every
//! attribute, `<name>.tdb` (the values of a fixed-size attribute, or the 8-byte offsets of a variable-size one) and
//! `<name>_var.tdb` (the values of a variable-size attribute), `__coords.tdb`, and the gzip-compressed book-keeping
//! `__book_keeping.tdb.gz`, which lists where each tile starts in each file.  A tile holds `capacity` cells (the
//! last one fewer); each tile is compressed on its own.
//!
//! The format was worked out from the MIT-licensed sources of TileDB (OmicsDataAutomation fork) and GenomicsDB.

use std::io::{Read, Write};
use std::path::{Path, PathBuf};

pub type Res<T> = Result<T, String>;

pub const TYPE_INT32: i8 = 0;
pub const TYPE_INT64: i8 = 1;
pub const TYPE_FLOAT32: i8 = 2;
pub const TYPE_CHAR: i8 = 4;
/// cell_val_num of a variable-size attribute
pub const VAR_NUM: i32 = i32::MAX;
pub const COMP_NONE: u8 = 0;
pub const COMP_GZIP: u8 = 1;
pub const PRE_DELTA: u8 = 1 << 4;
const VERSION_START: u32 = 0xFFFF_FFFF;

#[derive(Debug, Clone)]
pub struct Attr {
    pub name: String,
    pub typ: i8,
    pub cell_val_num: i32,
    pub compression: u8,
    pub level: i8,
    pub offsets_compression: u8,
    pub offsets_level: i8,
}

impl Attr {
    pub fn is_var(&self) -> bool {
        self.cell_val_num == VAR_NUM
    }
    pub fn type_size(&self) -> usize {
        type_size(self.typ)
    }
}

pub fn type_size(t: i8) -> usize {
    match t {
        0 | 2 | 9 => 4,
        1 | 3 | 10 => 8,
        7 | 8 => 2,
        _ => 1,
    }
}

#[derive(Debug, Clone)]
pub struct Schema {
    pub version: u32,
    pub array_workspace: String,
    pub array_name: String,
    pub dense: bool,
    pub tile_order: i8,
    pub cell_order: i8,
    pub capacity: i64,
    pub attrs: Vec<Attr>,
    pub dims: Vec<String>,
    pub domain: Vec<i64>,
    pub coords_type: i8,
    pub coords_compression: u8,
    pub coords_level: i8,
}

struct Cur<'a> {
    b: &'a [u8],
    p: usize,
}

impl<'a> Cur<'a> {
    fn take(&mut self, n: usize) -> Res<&'a [u8]> {
        if self.p + n > self.b.len() {
            return Err("truncated TileDB metadata".into());
        }
        let s = &self.b[self.p..self.p + n];
        self.p += n;
        Ok(s)
    }
    fn i32(&mut self) -> Res<i32> {
        Ok(i32::from_le_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn i64(&mut self) -> Res<i64> {
        Ok(i64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    fn u8(&mut self) -> Res<u8> {
        Ok(self.take(1)?[0])
    }
    fn string(&mut self) -> Res<String> {
        let n = self.i32()?;
        if n < 0 {
            return Err("bad string length in TileDB metadata".into());
        }
        Ok(String::from_utf8_lossy(self.take(n as usize)?).into_owned())
    }
}

impl Schema {
    pub fn read(array_dir: &Path) -> Res<Schema> {
        let p = array_dir.join("__array_schema.tdb");
        let b = std::fs::read(&p).map_err(|e| format!("{}: {e}", p.display()))?;
        Schema::parse(&b).map_err(|e| format!("{}: {e}", p.display()))
    }

    pub fn parse(b: &[u8]) -> Res<Schema> {
        let mut c = Cur { b, p: 0 };
        let tag = c.i32()? as u32;
        let version = VERSION_START.wrapping_sub(tag);
        if version != 2 {
            return Err(format!("unsupported TileDB array schema version {version} (GenomicsDB 1.5 writes version 2)"));
        }
        let array_workspace = c.string()?;
        let array_name = c.string()?;
        let dense = c.u8()? != 0;
        let tile_order = c.u8()? as i8;
        let cell_order = c.u8()? as i8;
        let capacity = c.i64()?;
        let na = c.i32()? as usize;
        let mut names = Vec::with_capacity(na);
        for _ in 0..na {
            names.push(c.string()?);
        }
        let nd = c.i32()? as usize;
        let mut dims = Vec::with_capacity(nd);
        for _ in 0..nd {
            dims.push(c.string()?);
        }
        let ds = c.i32()? as usize;
        let dom = c.take(ds)?;
        let te = c.i32()? as usize;
        c.take(te)?;
        let mut types = Vec::with_capacity(na + 1);
        for _ in 0..=na {
            types.push(c.u8()? as i8);
        }
        let mut cvn = Vec::with_capacity(na);
        for _ in 0..na {
            cvn.push(c.i32()?);
        }
        let mut comp = Vec::with_capacity(na + 1);
        for _ in 0..=na {
            comp.push(c.u8()?);
        }
        let mut lvl = Vec::with_capacity(na + 1);
        for _ in 0..=na {
            lvl.push(c.u8()? as i8);
        }
        let mut ocomp = Vec::with_capacity(na);
        for _ in 0..na {
            ocomp.push(c.u8()?);
        }
        let mut olvl = Vec::with_capacity(na);
        for _ in 0..na {
            olvl.push(c.u8()? as i8);
        }
        if c.p != b.len() {
            return Err("trailing bytes in the array schema".into());
        }
        if dense || nd != 2 || types[na] != TYPE_INT64 || ds != 32 {
            return Err("not a GenomicsDB array (expected a sparse 2-dimensional int64 array)".into());
        }
        let domain = dom.chunks(8).map(|x| i64::from_le_bytes(x.try_into().unwrap())).collect();
        let attrs = (0..na)
            .map(|i| Attr { name: names[i].clone(), typ: types[i], cell_val_num: cvn[i], compression: comp[i], level: lvl[i], offsets_compression: ocomp[i], offsets_level: olvl[i] })
            .collect();
        Ok(Schema { version, array_workspace, array_name, dense, tile_order, cell_order, capacity, attrs, dims, domain, coords_type: types[na], coords_compression: comp[na], coords_level: lvl[na] })
    }

    pub fn serialize(&self) -> Vec<u8> {
        let mut o = Vec::new();
        let put_s = |o: &mut Vec<u8>, s: &str| {
            o.extend_from_slice(&(s.len() as i32).to_le_bytes());
            o.extend_from_slice(s.as_bytes());
        };
        o.extend_from_slice(&(VERSION_START - self.version).to_le_bytes());
        put_s(&mut o, &self.array_workspace);
        put_s(&mut o, &self.array_name);
        o.push(self.dense as u8);
        o.push(self.tile_order as u8);
        o.push(self.cell_order as u8);
        o.extend_from_slice(&self.capacity.to_le_bytes());
        o.extend_from_slice(&(self.attrs.len() as i32).to_le_bytes());
        for a in &self.attrs {
            put_s(&mut o, &a.name);
        }
        o.extend_from_slice(&(self.dims.len() as i32).to_le_bytes());
        for d in &self.dims {
            put_s(&mut o, d);
        }
        o.extend_from_slice(&((self.domain.len() * 8) as i32).to_le_bytes());
        for d in &self.domain {
            o.extend_from_slice(&d.to_le_bytes());
        }
        o.extend_from_slice(&0i32.to_le_bytes()); // no tile extents
        for a in &self.attrs {
            o.push(a.typ as u8);
        }
        o.push(self.coords_type as u8);
        for a in &self.attrs {
            o.extend_from_slice(&a.cell_val_num.to_le_bytes());
        }
        for a in &self.attrs {
            o.push(a.compression);
        }
        o.push(self.coords_compression);
        for a in &self.attrs {
            o.push(a.level as u8);
        }
        o.push(self.coords_level as u8);
        for a in &self.attrs {
            o.push(a.offsets_compression);
        }
        for a in &self.attrs {
            o.push(a.offsets_level as u8);
        }
        o
    }

    pub fn attr_index(&self, name: &str) -> Option<usize> {
        self.attrs.iter().position(|a| a.name == name)
    }
}

/// The values of one attribute over all the cells of a fragment.
#[derive(Debug, Clone)]
pub enum Column {
    Fixed { cell_size: usize, data: Vec<u8> },
    /// `offsets` has one more entry than there are cells
    Var { offsets: Vec<u64>, data: Vec<u8> },
}

impl Column {
    pub fn cell(&self, i: usize) -> &[u8] {
        match self {
            Column::Fixed { cell_size, data } => &data[i * cell_size..(i + 1) * cell_size],
            Column::Var { offsets, data } => &data[offsets[i] as usize..offsets[i + 1] as usize],
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct BookKeeping {
    pub non_empty_domain: Vec<i64>,
    pub mbrs: Vec<[i64; 4]>,
    pub bounding_coords: Vec<[i64; 4]>,
    /// per attribute, then the coordinates
    pub tile_offsets: Vec<Vec<i64>>,
    pub tile_var_offsets: Vec<Vec<i64>>,
    pub tile_var_sizes: Vec<Vec<i64>>,
    pub last_tile_cell_num: i64,
}

impl BookKeeping {
    pub fn parse(b: &[u8], attribute_num: usize) -> Res<BookKeeping> {
        let mut c = Cur { b, p: 0 };
        let mut k = BookKeeping::default();
        let n = c.i64()? as usize;
        for _ in 0..n / 8 {
            k.non_empty_domain.push(c.i64()?);
        }
        let quad = |c: &mut Cur| -> Res<[i64; 4]> { Ok([c.i64()?, c.i64()?, c.i64()?, c.i64()?]) };
        for _ in 0..c.i64()? {
            k.mbrs.push(quad(&mut c)?);
        }
        for _ in 0..c.i64()? {
            k.bounding_coords.push(quad(&mut c)?);
        }
        let list = |c: &mut Cur| -> Res<Vec<i64>> {
            let n = c.i64()?;
            (0..n).map(|_| c.i64()).collect()
        };
        for _ in 0..=attribute_num {
            k.tile_offsets.push(list(&mut c)?);
        }
        for _ in 0..attribute_num {
            k.tile_var_offsets.push(list(&mut c)?);
        }
        for _ in 0..attribute_num {
            k.tile_var_sizes.push(list(&mut c)?);
        }
        k.last_tile_cell_num = c.i64()?;
        Ok(k)
    }

    pub fn serialize(&self) -> Vec<u8> {
        let mut o = Vec::new();
        o.extend_from_slice(&((self.non_empty_domain.len() * 8) as u64).to_le_bytes());
        for v in &self.non_empty_domain {
            o.extend_from_slice(&v.to_le_bytes());
        }
        for quads in [&self.mbrs, &self.bounding_coords] {
            o.extend_from_slice(&(quads.len() as i64).to_le_bytes());
            for q in quads {
                for v in q {
                    o.extend_from_slice(&v.to_le_bytes());
                }
            }
        }
        for lists in [&self.tile_offsets, &self.tile_var_offsets, &self.tile_var_sizes] {
            for l in lists {
                o.extend_from_slice(&(l.len() as i64).to_le_bytes());
                for v in l {
                    o.extend_from_slice(&v.to_le_bytes());
                }
            }
        }
        o.extend_from_slice(&self.last_tile_cell_num.to_le_bytes());
        o
    }
}

pub struct Fragment {
    pub dir: PathBuf,
    pub book: BookKeeping,
}

/// The fragments of an array, oldest first (the directory name ends in the creation time in milliseconds).
pub fn fragments(array_dir: &Path, schema: &Schema) -> Res<Vec<Fragment>> {
    let mut v = Vec::new();
    for e in std::fs::read_dir(array_dir).map_err(|e| format!("{}: {e}", array_dir.display()))? {
        let e = e.map_err(|e| e.to_string())?;
        let name = e.file_name().to_string_lossy().into_owned();
        let dir = e.path();
        if !name.starts_with("__") || !dir.join("__tiledb_fragment.tdb").exists() {
            continue;
        }
        let bp = dir.join("__book_keeping.tdb.gz");
        let mut raw = Vec::new();
        flate2::read::MultiGzDecoder::new(std::fs::File::open(&bp).map_err(|e| format!("{}: {e}", bp.display()))?)
            .read_to_end(&mut raw)
            .map_err(|e| format!("{}: {e}", bp.display()))?;
        let book = BookKeeping::parse(&raw, schema.attrs.len()).map_err(|e| format!("{}: {e}", bp.display()))?;
        let stamp: u64 = name.rsplit('_').next().and_then(|s| s.parse().ok()).unwrap_or(0);
        v.push((stamp, name, Fragment { dir, book }));
    }
    v.sort_by(|a, b| (a.0, &a.1).cmp(&(b.0, &b.1)));
    Ok(v.into_iter().map(|x| x.2).collect())
}

fn decompress(compression: u8, raw: &[u8], what: &Path) -> Res<Vec<u8>> {
    if compression & 0xC0 != 0 {
        return Err(format!("{}: unsupported TileDB post-compression filter", what.display()));
    }
    match compression & 0x0F {
        COMP_NONE => Ok(raw.to_vec()),
        COMP_GZIP => {
            let mut o = Vec::new();
            flate2::read::ZlibDecoder::new(raw).read_to_end(&mut o).map_err(|e| format!("{}: {e}", what.display()))?;
            Ok(o)
        }
        other => Err(format!("{}: unsupported TileDB compression {other} (only gzip, which GATK uses, and none are read)", what.display())),
    }
}

fn undelta(b: &mut [u8], stride: usize) {
    let n = b.len() / 8;
    for i in stride..n {
        let prev = u64::from_le_bytes(b[(i - stride) * 8..(i - stride + 1) * 8].try_into().unwrap());
        let cur = u64::from_le_bytes(b[i * 8..(i + 1) * 8].try_into().unwrap());
        b[i * 8..(i + 1) * 8].copy_from_slice(&cur.wrapping_add(prev).to_le_bytes());
    }
}

fn pre_filter(compression: u8, what: &Path) -> Res<bool> {
    match compression & 0x30 {
        0 => Ok(false),
        x if x == PRE_DELTA => Ok(true),
        _ => Err(format!("{}: unsupported TileDB pre-compression filter", what.display())),
    }
}

/// Reads the tiles of one file: `offsets[i]` is where tile i starts.
fn read_tiles(path: &Path, offsets: &[i64], compression: u8) -> Res<Vec<Vec<u8>>> {
    let data = match std::fs::read(path) {
        Ok(d) => d,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Vec::new(),
        Err(e) => return Err(format!("{}: {e}", path.display())),
    };
    let mut tiles = Vec::with_capacity(offsets.len());
    for (i, &o) in offsets.iter().enumerate() {
        let end = if i + 1 < offsets.len() { offsets[i + 1] as usize } else { data.len() };
        let o = o as usize;
        if o > end || end > data.len() {
            return Err(format!("{}: tile offsets outside the file", path.display()));
        }
        tiles.push(if end > o { decompress(compression, &data[o..end], path)? } else { Vec::new() });
    }
    Ok(tiles)
}

impl Fragment {
    /// (row, column) of every cell, in the order the cells are stored (column-major for GenomicsDB).
    pub fn coords(&self, schema: &Schema) -> Res<Vec<(i64, i64)>> {
        let path = self.dir.join("__coords.tdb");
        let delta = pre_filter(schema.coords_compression, &path)?;
        let mut out = Vec::new();
        for mut t in read_tiles(&path, &self.book.tile_offsets[schema.attrs.len()], schema.coords_compression)? {
            if delta {
                undelta(&mut t, 2);
            }
            for c in t.chunks_exact(16) {
                out.push((i64::from_le_bytes(c[..8].try_into().unwrap()), i64::from_le_bytes(c[8..].try_into().unwrap())));
            }
        }
        Ok(out)
    }

    pub fn column(&self, schema: &Schema, attr: usize) -> Res<Column> {
        let a = &schema.attrs[attr];
        let path = self.dir.join(format!("{}.tdb", a.name));
        if !a.is_var() {
            if pre_filter(a.compression, &path)? {
                return Err(format!("{}: delta-encoded attribute values are not supported", path.display()));
            }
            let mut data = Vec::new();
            for t in read_tiles(&path, &self.book.tile_offsets[attr], a.compression)? {
                data.extend_from_slice(&t);
            }
            return Ok(Column::Fixed { cell_size: a.type_size() * a.cell_val_num as usize, data });
        }
        let delta = pre_filter(a.offsets_compression, &path)?;
        let vpath = self.dir.join(format!("{}_var.tdb", a.name));
        if pre_filter(a.compression, &vpath)? {
            return Err(format!("{}: delta-encoded attribute values are not supported", vpath.display()));
        }
        let otiles = read_tiles(&path, &self.book.tile_offsets[attr], a.offsets_compression)?;
        let vtiles = read_tiles(&vpath, &self.book.tile_var_offsets[attr], a.compression)?;
        if otiles.len() != vtiles.len() {
            return Err(format!("{}: {} offset tiles for {} value tiles", path.display(), otiles.len(), vtiles.len()));
        }
        let mut offsets: Vec<u64> = Vec::new();
        let mut data: Vec<u8> = Vec::new();
        for (mut ot, vt) in otiles.into_iter().zip(vtiles) {
            if delta {
                undelta(&mut ot, 1);
            }
            let base = data.len() as u64;
            let mut first: Option<u64> = None;
            for c in ot.chunks_exact(8) {
                let v = u64::from_le_bytes(c.try_into().unwrap());
                let f = *first.get_or_insert(v);
                let rel = v.wrapping_sub(f);
                if rel > vt.len() as u64 {
                    return Err(format!("{}: cell offset outside its tile", path.display()));
                }
                offsets.push(base + rel);
            }
            data.extend_from_slice(&vt);
        }
        offsets.push(data.len() as u64);
        Ok(Column::Var { offsets, data })
    }
}

/// zlib-compresses one tile (the default level, as TileDB does for level -1).
pub fn compress(compression: u8, raw: &[u8]) -> Vec<u8> {
    match compression & 0x0F {
        COMP_GZIP => {
            let mut e = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
            e.write_all(raw).expect("in-memory write");
            e.finish().expect("in-memory write")
        }
        _ => raw.to_vec(),
    }
}

pub fn delta_u64(b: &mut [u8], stride: usize) {
    let n = b.len() / 8;
    for i in (stride..n).rev() {
        let prev = u64::from_le_bytes(b[(i - stride) * 8..(i - stride + 1) * 8].try_into().unwrap());
        let cur = u64::from_le_bytes(b[i * 8..(i + 1) * 8].try_into().unwrap());
        b[i * 8..(i + 1) * 8].copy_from_slice(&cur.wrapping_sub(prev).to_le_bytes());
    }
}

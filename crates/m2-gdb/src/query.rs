//! What GATK sees when it reads `gendb://workspace`: GenomicsDB scans the cells of an array in column (position)
//! order and combines the calls that are open at each position into one multi-sample VCF record
//! (`VariantQueryProcessor::scan_and_operate` + `BroadCombinedGVCFOperator` in GenomicsDB 1.5.4).
//!
//! The records are produced as VCF text lines, the form in which GATK receives them from the native library.
//! Like GATK's default (`--call-genotypes false`) every genotype is a no-call that keeps its ploidy and phasing.
//!
//! Limits (reported as errors or left out, never guessed): fields whose length depends on the number of genotypes
//! (PL) are only passed through when no call has them; INFO fields are combined only for the operations Mutect2
//! data needs (the depth sum `DP`, and element-wise sums of allele-specific tables such as `AS_SB_TABLE`), other
//! INFO fields are dropped exactly as GenomicsDB drops fields without a combine operation, and those with a combine
//! operation this port does not implement are listed in `Scan::skipped_info`.

use crate::tiledb::{self, Column, Res, Schema};
use crate::workspace::Workspace;
use std::collections::{BTreeSet, HashMap};

const INT_MISSING: i32 = i32::MIN;
const INT_VECTOR_END: i32 = i32::MIN + 1;
const FLOAT_MISSING: u32 = 0x7F80_0001;
const FLOAT_VECTOR_END: u32 = 0x7F80_0002;
const NON_REF: &str = "&";

#[derive(Debug, Clone, PartialEq)]
enum Val {
    None,
    I(Vec<i32>),
    F(Vec<f32>),
    S(Vec<u8>),
    /// a two-dimensional field: one byte string per first-dimension entry
    TwoD(Vec<Vec<u8>>),
}

impl Val {
    fn valid(&self) -> bool {
        !matches!(self, Val::None)
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Len {
    Other,
    R,
    A,
    G,
    /// phased ploidy: allele, phase, allele, ...
    PP,
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Kind {
    Skip,
    Info,
    Format,
    Gt,
    DpInfo,
    DpFormat,
    MinDp,
    Pl,
}

struct Plan {
    attr: usize,
    vcf_name: String,
    kind: Kind,
    len: Len,
    two_d: bool,
    typ: i8,
    /// INFO fields that take part in the combine step (m_INFO_fields_vec)
    info_combined: bool,
    delims: (String, String),
    remap_missing_with_non_ref: bool,
}

#[derive(Default, Clone)]
struct Call {
    valid: bool,
    begin: i64,
    end: i64,
    reference: String,
    alt: Vec<String>,
    del_or_mnv: bool,
    vals: Vec<Val>,
}

fn is_symbolic(a: &str) -> bool {
    a == NON_REF || a == "*" || (!a.is_empty() && ((a.starts_with('<') && a.ends_with('>')) || a.contains('[') || a.contains(']')))
}

fn is_deletion(reference: &str, alt: &str) -> bool {
    reference.len() > 1 && (alt == "*" || (!is_symbolic(alt) && alt.len() < reference.len()))
}

fn is_mnv(reference: &str, alt: &str) -> bool {
    reference.len() > 1
        && !is_symbolic(alt)
        && alt.len() == reference.len()
        && reference.bytes().zip(alt.bytes()).filter(|(a, b)| a != b).count() > 1
}

/// htslib's rendering of a float in VCF text (kputd: %g with 6 significant digits).
pub fn format_float(v: f32) -> String {
    let d = v as f64;
    if d == 0.0 {
        return if d.is_sign_negative() { "-0".into() } else { "0".into() };
    }
    if !d.is_finite() {
        return if d.is_nan() { "nan".into() } else if d > 0.0 { "inf".into() } else { "-inf".into() };
    }
    let e = format!("{:.5e}", d);
    let (mant, exp) = e.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    if !(-5..6).contains(&exp) {
        let m = mant.trim_end_matches('0').trim_end_matches('.');
        return format!("{m}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs());
    }
    let s = format!("{:.*}", (5 - exp).max(0) as usize, d);
    if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        s
    }
}

fn decode_two_d(b: &[u8]) -> Option<Vec<Vec<u8>>> {
    let u = |p: usize| -> Option<usize> { Some(u64::from_le_bytes(b.get(p..p + 8)?.try_into().ok()?) as usize) };
    let size = u(0)?;
    let n = u(8 + size)?;
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let (s, e) = (u(16 + size + 8 * i)?, u(16 + size + 8 * (i + 1))?);
        out.push(b.get(8 + s..8 + e)?.to_vec());
    }
    Some(out)
}

/// One array of a workspace, loaded for scanning.
struct Loaded {
    /// (column, row, fragment, cell index) in scan order
    order: Vec<(i64, i64, u32, u32)>,
    /// per fragment: one column per planned attribute (None when not loaded)
    columns: Vec<Vec<Option<Column>>>,
}

pub struct Scan<'a> {
    ws: &'a Workspace,
    /// INFO fields with a combine operation this port does not implement (they are left out of the records)
    pub skipped_info: Vec<String>,
}

/// One combined record, as the text line GenomicsDB hands to GATK (without the newline).
pub struct Record {
    pub contig: usize,
    /// 1-based
    pub start: i64,
    pub end: i64,
    pub line: String,
}

impl<'a> Scan<'a> {
    pub fn new(ws: &'a Workspace) -> Scan<'a> {
        Scan { ws, skipped_info: Vec::new() }
    }

    /// The header GATK reads from the workspace: vcfheader.vcf plus the sample columns.
    pub fn header_lines(&self) -> Vec<String> {
        let mut h: Vec<String> = self.ws.header.iter().filter(|l| l.starts_with("##")).cloned().collect();
        for c in &self.ws.contigs {
            let id = format!("##contig=<ID={},", c.name);
            let id2 = format!("##contig=<ID={}>", c.name);
            if !h.iter().any(|l| l.starts_with(&id) || *l == id2) {
                h.push(format!("##contig=<ID={},length={}>", c.name, c.length));
            }
        }
        // htslib, through which GenomicsDB hands the header over, always has the PASS filter
        if !h.iter().any(|l| l.starts_with("##FILTER=<ID=PASS,")) {
            let at = h.iter().position(|l| !l.starts_with("##fileformat")).unwrap_or(h.len());
            h.insert(at, "##FILTER=<ID=PASS,Description=\"All filters passed\">".to_string());
        }
        let mut cols = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT".to_string();
        for s in &self.ws.samples {
            cols.push('\t');
            cols.push_str(s);
        }
        h.push(cols);
        h
    }

    fn plans(&mut self, schema: &Schema) -> Res<(Vec<Plan>, [usize; 3])> {
        let find = |n: &str| schema.attr_index(n).ok_or_else(|| format!("array {}: no {n} attribute", schema.array_name));
        let known = [find("END")?, find("REF")?, find("ALT")?];
        let mut plans = Vec::new();
        for (i, a) in schema.attrs.iter().enumerate() {
            if known.contains(&i) || matches!(a.name.as_str(), "ID" | "QUAL" | "FILTER") {
                continue;
            }
            let (fname, forced_format) = match a.name.strip_suffix("_FORMAT") {
                Some(base) if self.ws.fields.iter().any(|f| f.name == base && f.is_format() && f.is_info()) => (base, true),
                _ => (a.name.as_str(), false),
            };
            let Some(f) = self.ws.fields.iter().find(|f| f.name == fname) else { continue };
            let is_info = !forced_format && f.is_info();
            let len = match f.lengths.first().map(String::as_str) {
                Some("R") => Len::R,
                Some("A") => Len::A,
                Some("G") => Len::G,
                Some("PP") | Some("P") => Len::PP,
                _ => Len::Other,
            };
            let two_d = f.lengths.len() > 1;
            let mut kind = if is_info { Kind::Info } else { Kind::Format };
            let mut info_combined = false;
            if is_info {
                if f.name == "DP" && f.combine.as_deref().map_or(true, |c| c == "DP") {
                    kind = Kind::DpInfo;
                } else {
                    match f.combine.as_deref() {
                        Some("element_wise_sum") if two_d && a.typ == tiledb::TYPE_CHAR => info_combined = true,
                        None => kind = Kind::Skip,
                        Some(_) => {
                            if !self.skipped_info.contains(&f.name) {
                                self.skipped_info.push(f.name.clone());
                            }
                            kind = Kind::Skip;
                        }
                    }
                }
            } else if f.name == "GT" {
                kind = Kind::Gt;
            } else if forced_format && f.name == "DP" {
                kind = Kind::DpFormat;
            } else if f.name == "MIN_DP" {
                kind = Kind::MinDp;
            } else if f.name == "PL" {
                kind = Kind::Pl;
            }
            if kind == Kind::Skip {
                continue;
            }
            if !matches!(a.typ, tiledb::TYPE_INT32 | tiledb::TYPE_FLOAT32 | tiledb::TYPE_CHAR) {
                return Err(format!("array {}: attribute {} has an unsupported TileDB type {}", schema.array_name, a.name, a.typ));
            }
            // the element type of a two-dimensional field comes from the vid mapping; the attribute holds bytes
            let typ = if two_d { if f.types.first().is_some_and(|t| t.eq_ignore_ascii_case("float")) { tiledb::TYPE_FLOAT32 } else { tiledb::TYPE_INT32 } } else { a.typ };
            plans.push(Plan {
                attr: i,
                vcf_name: f.name.clone(),
                kind,
                len,
                two_d,
                typ,
                info_combined,
                delims: (f.delimiters.first().cloned().unwrap_or_else(|| "|".into()), f.delimiters.get(1).cloned().unwrap_or_else(|| ",".into())),
                remap_missing_with_non_ref: !f.disable_remap_missing_with_non_ref,
            });
        }
        Ok((plans, known))
    }

    /// Scans one array completely, calling `emit` for every combined record in position order.
    /// `ref_base(contig, 0-based position)` supplies the reference base of records that start inside a deletion.
    pub fn scan_array(&mut self, array: &str, ref_base: &mut dyn FnMut(&str, i64) -> Res<u8>, emit: &mut dyn FnMut(Record) -> Res<()>) -> Res<()> {
        let dir = self.ws.path.join(array);
        let schema = Schema::read(&dir)?;
        // GATK queries an array over its own interval (the `contig$start$end` of its name): a call stored before
        // the interval, because it reaches into it, is open at the first position but has no record of its own.
        let mut parts = array.rsplitn(3, '$');
        let bounds = match (parts.next().and_then(|e| e.parse::<i64>().ok()), parts.next().and_then(|s| s.parse::<i64>().ok()), parts.next()) {
            (Some(end), Some(start), Some(contig)) => self.ws.contigs.iter().position(|c| c.name == contig).map(|c| (c, start, end)),
            _ => None,
        };
        let emit_all = emit;
        let emit: &mut dyn FnMut(Record) -> Res<()> = &mut |r: Record| match bounds {
            Some((c, start, end)) if r.contig != c || r.start < start || r.start > end => Ok(()),
            _ => emit_all(r),
        };
        if schema.cell_order != 1 {
            return Err(format!("{}: only column-major arrays (what GenomicsDBImport writes) are read", dir.display()));
        }
        let (plans, known) = self.plans(&schema)?;
        let frags = tiledb::fragments(&dir, &schema)?;
        let mut loaded = Loaded { order: Vec::new(), columns: Vec::new() };
        for (fi, f) in frags.iter().enumerate() {
            let coords = f.coords(&schema)?;
            let mut cols: Vec<Option<Column>> = (0..schema.attrs.len()).map(|_| None).collect();
            for &k in known.iter().chain(plans.iter().map(|p| &p.attr)) {
                cols[k] = Some(f.column(&schema, k)?);
            }
            for (ci, &(row, col)) in coords.iter().enumerate() {
                loaded.order.push((col, row, fi as u32, ci as u32));
            }
            loaded.columns.push(cols);
        }
        if !loaded.order.windows(2).all(|w| (w[0].0, w[0].1) <= (w[1].0, w[1].1)) {
            loaded.order.sort_by_key(|x| (x.0, x.1, x.2));
        }
        let n_rows = self.ws.samples.len();
        let mut st = State { ws: self.ws, plans: &plans, calls: vec![Call::default(); n_rows], pq: BTreeSet::new(), num_del: 0 };
        let mut current: i64 = -1;
        let cell_i64 = |c: &Column, i: usize| i64::from_le_bytes(c.cell(i)[..8].try_into().unwrap());
        for &(col, row, fi, ci) in &loaded.order {
            let cols = &loaded.columns[fi as usize];
            let ci = ci as usize;
            let end_v = cell_i64(cols[known[0]].as_ref().unwrap(), ci);
            if col > end_v {
                continue; // the copy of an interval stored at its end
            }
            if row < 0 || row as usize >= n_rows {
                return Err(format!("{}: a cell of row {row}, but callset.json has {n_rows} samples", dir.display()));
            }
            if current < 0 {
                current = col;
            }
            if col != current {
                st.ranges(&mut current, col, false, ref_base, emit)?;
                current = col;
            }
            let r = row as usize;
            if st.calls[r].valid && st.calls[r].end >= col {
                st.pq.remove(&(st.calls[r].end, r));
                if !st.calls[r].del_or_mnv {
                    let (ci, pos) = self.ws.locate(col).unwrap_or((0, col));
                    return Err(format!("Unhandled overlapping variants around {}:{} for {}", self.ws.contigs[ci].name, pos, self.ws.samples[r]));
                }
                st.num_del -= 1;
            }
            // gt_fill_row
            let call = &mut st.calls[r];
            call.valid = true;
            call.begin = col;
            call.end = end_v;
            call.reference = String::from_utf8_lossy(cols[known[1]].as_ref().unwrap().cell(ci)).into_owned();
            call.alt = String::from_utf8_lossy(cols[known[2]].as_ref().unwrap().cell(ci)).split('|').filter(|s| !s.is_empty()).map(str::to_string).collect();
            call.vals.clear();
            for p in &plans {
                call.vals.push(decode(p, cols[p.attr].as_ref().unwrap().cell(ci)));
            }
            call.del_or_mnv = call.alt.iter().any(|a| is_deletion(&call.reference, a) || is_mnv(&call.reference, a));
            st.pq.insert((end_v, r));
            if call.del_or_mnv {
                st.num_del += 1;
            }
        }
        st.ranges(&mut current, 0, true, ref_base, emit)
    }
}

fn decode(p: &Plan, b: &[u8]) -> Val {
    if b.is_empty() {
        return Val::None;
    }
    if p.two_d {
        return if b.iter().all(|&x| x == 0x7F) { Val::None } else { decode_two_d(b).map_or(Val::None, Val::TwoD) };
    }
    match p.typ {
        tiledb::TYPE_INT32 => {
            let v: Vec<i32> = b.chunks_exact(4).map(|x| i32::from_le_bytes(x.try_into().unwrap())).collect();
            if v.iter().all(|&x| x == i32::MAX) { Val::None } else { Val::I(v) }
        }
        tiledb::TYPE_FLOAT32 => {
            let v: Vec<f32> = b.chunks_exact(4).map(|x| f32::from_le_bytes(x.try_into().unwrap())).collect();
            if v.iter().all(|x| x.to_bits() == f32::MAX.to_bits()) { Val::None } else { Val::F(v) }
        }
        _ => {
            if b.iter().all(|&x| x == 0x7F) { Val::None } else { Val::S(b.to_vec()) }
        }
    }
}

struct State<'a> {
    ws: &'a Workspace,
    plans: &'a [Plan],
    calls: Vec<Call>,
    /// (end column, row) of the open calls
    pq: BTreeSet<(i64, usize)>,
    num_del: u64,
}

/// input allele index for every merged allele index
type Lut = Vec<Option<usize>>;

fn remap_1d<T: Copy>(input: &[T], lut: &Lut, n_merged: usize, non_ref_input: Option<usize>, alt_only: bool, missing: T) -> Vec<T> {
    let length = if alt_only { n_merged - 1 } else { n_merged };
    (0..length)
        .map(|j| {
            let allele = if alt_only { j + 1 } else { j };
            match lut.get(allele).copied().flatten().or(non_ref_input) {
                None => missing,
                Some(ia) => {
                    let ij = if alt_only { ia.wrapping_sub(1) } else { ia };
                    input.get(ij).copied().unwrap_or(missing)
                }
            }
        })
        .collect()
}

fn remap_val(p: &Plan, v: &Val, lut: &Lut, n_merged: usize, non_ref_input: Option<usize>) -> Res<Val> {
    let alt_only = p.len == Len::A;
    Ok(match v {
        Val::None => Val::None,
        _ if p.len == Len::G => return Err(format!("the workspace holds {} values: fields with one value per genotype are not supported when reading GenomicsDB", p.vcf_name)),
        Val::I(x) => Val::I(remap_1d(x, lut, n_merged, non_ref_input, alt_only, INT_MISSING)),
        Val::F(x) => Val::F(remap_1d(x, lut, n_merged, non_ref_input, alt_only, f32::from_bits(FLOAT_MISSING))),
        Val::TwoD(x) => {
            let length = if alt_only { n_merged - 1 } else { n_merged };
            Val::TwoD(
                (0..length)
                    .map(|j| {
                        let allele = if alt_only { j + 1 } else { j };
                        match lut.get(allele).copied().flatten().or(non_ref_input) {
                            None => Vec::new(),
                            Some(ia) => x.get(if alt_only { ia.wrapping_sub(1) } else { ia }).cloned().unwrap_or_default(),
                        }
                    })
                    .collect(),
            )
        }
        Val::S(_) => return Err(format!("{}: a character field whose length depends on the alleles is not supported", p.vcf_name)),
    })
}

impl State<'_> {
    /// VariantQueryProcessor::handle_gvcf_ranges
    fn ranges(&mut self, current: &mut i64, next_start: i64, last: bool, ref_base: &mut dyn FnMut(&str, i64) -> Res<u8>, emit: &mut dyn FnMut(Record) -> Res<()>) -> Res<()> {
        while let Some(&(top_end, _)) = self.pq.iter().next() {
            if !(*current < next_start || last) {
                break;
            }
            let mut min_end = if last || top_end < next_start - 1 { top_end } else { next_start - 1 };
            if self.num_del > 0 {
                min_end = *current;
            }
            self.operate(*current, min_end, ref_base, emit)?;
            while let Some(&(e, r)) = self.pq.iter().next() {
                if e != min_end {
                    break;
                }
                if self.calls[r].del_or_mnv {
                    self.num_del -= 1;
                }
                self.calls[r].valid = false;
                self.pq.remove(&(e, r));
            }
            *current = min_end + 1;
        }
        Ok(())
    }

    /// BroadCombinedGVCFOperator::handle_deletions: a call that began before this position turns into a spanning
    /// deletion (`*`), keeping the values of its reference allele and of one deletion allele.
    fn handle_deletions(&mut self, begin: i64) -> Res<()> {
        let plans = self.plans;
        let pl = plans.iter().position(|p| p.kind == Kind::Pl);
        let gt = plans.iter().position(|p| p.kind == Kind::Gt);
        for c in self.calls.iter_mut().filter(|c| c.valid) {
            if !(c.del_or_mnv && begin > c.begin) {
                continue;
            }
            for (i, p) in plans.iter().enumerate() {
                if p.info_combined {
                    c.vals[i] = Val::None;
                }
            }
            if c.alt.first().map(String::as_str) == Some("*") && (c.alt.len() == 1 || (c.alt.len() == 2 && c.alt[1] == NON_REF)) {
                continue;
            }
            let ploidy = match gt.map(|g| &c.vals[g]) {
                Some(Val::I(g)) => (g.len() + 1) / 2,
                _ => 0,
            };
            let pl_vec: Option<&Vec<i32>> = match pl.map(|i| &c.vals[i]) {
                Some(Val::I(v)) => Some(v),
                _ => None,
            };
            if pl_vec.is_some() && !(1..=2).contains(&ploidy) {
                return Err("the workspace holds PL values for a ploidy other than 1 or 2: not supported when reading GenomicsDB".into());
            }
            let mut lowest: Option<usize> = None;
            let mut lowest_pl = i32::MAX;
            let mut non_ref: Option<usize> = None;
            for (i, a) in c.alt.iter().enumerate() {
                let idx = i + 1;
                if is_deletion(&c.reference, a) || is_mnv(&c.reference, a) {
                    if lowest.is_none() {
                        lowest = Some(idx);
                    }
                    if let Some(plv) = pl_vec {
                        // the index of the homozygous genotype of this allele
                        let g = if ploidy == 1 { idx } else { idx * (idx + 1) / 2 + idx };
                        if g < plv.len() && plv[g] < lowest_pl {
                            lowest_pl = plv[g];
                            lowest = Some(idx);
                        }
                    }
                } else if a == NON_REF {
                    non_ref = Some(idx);
                }
            }
            let lowest = lowest.ok_or("a call marked as a deletion has no deletion allele")?;
            let mut lut: Lut = vec![Some(0), Some(lowest)];
            if let Some(n) = non_ref {
                lut.push(Some(n));
            }
            let n_reduced = lut.len();
            for (i, p) in plans.iter().enumerate() {
                if matches!(p.len, Len::R | Len::A | Len::G) && c.vals[i].valid() {
                    c.vals[i] = remap_val(p, &c.vals[i], &lut, n_reduced, non_ref)?;
                }
            }
            c.reference = "N".into();
            c.alt = if non_ref.is_some() { vec!["*".into(), NON_REF.into()] } else { vec!["*".into()] };
        }
        Ok(())
    }

    fn operate(&mut self, begin: i64, end: i64, ref_base: &mut dyn FnMut(&str, i64) -> Res<u8>, emit: &mut dyn FnMut(Record) -> Res<()>) -> Res<()> {
        self.handle_deletions(begin)?;
        let plans = self.plans;
        let rows: Vec<usize> = (0..self.calls.len()).filter(|&r| self.calls[r].valid).collect();
        // VariantOperations::merge_reference_allele
        let mut merged_ref = String::from("N");
        for &r in &rows {
            let c = &self.calls[r];
            if c.begin < begin {
                continue;
            }
            let in_the_middle = merged_ref.as_bytes()[0] == b'N';
            if c.reference.len() > merged_ref.len() {
                if in_the_middle {
                    merged_ref = c.reference.clone();
                } else {
                    let tail = c.reference[merged_ref.len()..].to_string();
                    merged_ref.push_str(&tail);
                }
            } else if in_the_middle && !c.reference.starts_with('N') && !c.reference.is_empty() {
                merged_ref = c.reference.clone();
            }
        }
        // VariantOperations::merge_alt_alleles
        let mut seen: HashMap<String, usize> = HashMap::new();
        let mut merged_alts: Vec<String> = Vec::new();
        let mut in2m: HashMap<usize, Vec<Option<usize>>> = HashMap::new();
        let mut non_ref_input: HashMap<usize, usize> = HashMap::new();
        for &r in &rows {
            let c = &self.calls[r];
            let suffix = if c.reference.len() < merged_ref.len() { &merged_ref[c.reference.len()..] } else { "" };
            let mut map = vec![None; c.alt.len() + 1];
            map[0] = Some(0);
            for (i, a) in c.alt.iter().enumerate() {
                if a == NON_REF {
                    non_ref_input.insert(r, i + 1);
                    continue;
                }
                let allele = if !suffix.is_empty() && !is_symbolic(a) { format!("{a}{suffix}") } else { a.clone() };
                let idx = match seen.get(&allele) {
                    Some(&i) => i,
                    None => {
                        merged_alts.push(allele.clone());
                        seen.insert(allele, merged_alts.len());
                        merged_alts.len()
                    }
                };
                map[i + 1] = Some(idx);
            }
            in2m.insert(r, map);
        }
        let non_ref_exists = !non_ref_input.is_empty();
        if non_ref_exists {
            merged_alts.push(NON_REF.into());
            for (&r, &i) in &non_ref_input {
                in2m.get_mut(&r).unwrap()[i] = Some(merged_alts.len());
            }
        }
        let n_merged = merged_alts.len() + 1;
        let reference_block_only = merged_ref.len() == 1 && merged_alts.len() == 1 && merged_alts[0] == NON_REF;
        let remapping = !reference_block_only;
        let luts: HashMap<usize, Lut> = rows
            .iter()
            .map(|&r| {
                let mut l: Lut = vec![None; n_merged];
                for (i, m) in in2m[&r].iter().enumerate() {
                    if let Some(m) = m {
                        l[*m] = Some(i);
                    }
                }
                (r, l)
            })
            .collect();
        let remapped = |p: &Plan, r: usize, v: &Val| -> Res<Val> {
            if remapping && matches!(p.len, Len::R | Len::A | Len::G) && v.valid() {
                let nr = if non_ref_exists && p.remap_missing_with_non_ref { non_ref_input.get(&r).copied() } else { None };
                remap_val(p, v, &luts[&r], n_merged, nr)
            } else {
                Ok(v.clone())
            }
        };

        let (contig, pos) = self.ws.locate(begin).ok_or_else(|| format!("Unknown contig for position {begin}"))?;
        let cname = &self.ws.contigs[contig].name;
        if merged_ref == "N" {
            let b = ref_base(cname, pos)?;
            merged_ref = if matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't') { (b.to_ascii_uppercase() as char).to_string() } else { "N".into() };
        }
        let mut line = String::with_capacity(256);
        line.push_str(cname);
        line.push('\t');
        line.push_str(&(pos + 1).to_string());
        line.push_str("\t.\t");
        line.push_str(&merged_ref);
        line.push('\t');
        if merged_alts.is_empty() {
            line.push('.');
        }
        for (i, a) in merged_alts.iter().enumerate() {
            if i > 0 {
                line.push(',');
            }
            line.push_str(if a == NON_REF { "<NON_REF>" } else { a });
        }
        line.push_str("\t.\t.\t");

        // INFO
        let mut info: Vec<String> = Vec::new();
        let vcf_end = end - self.ws.contigs[contig].offset + 1;
        if end > begin {
            info.push(format!("END={vcf_end}"));
        }
        for (pi, p) in plans.iter().enumerate().filter(|(_, p)| p.info_combined) {
            // element-wise sum of a two-dimensional field
            let mut acc: Vec<Vec<Option<f64>>> = Vec::new();
            let mut any_valid = false;
            for &r in &rows {
                let Val::TwoD(entries) = remapped(p, r, &self.calls[r].vals[pi])? else { continue };
                if entries.len() > acc.len() {
                    acc.resize(entries.len(), Vec::new());
                }
                for (d0, e) in entries.iter().enumerate() {
                    let n = e.len() / 4;
                    if n > acc[d0].len() {
                        acc[d0].resize(n, None);
                    }
                    for i in 0..n {
                        let raw: [u8; 4] = e[i * 4..i * 4 + 4].try_into().unwrap();
                        let new = if p.typ == tiledb::TYPE_FLOAT32 {
                            let b = u32::from_le_bytes(raw);
                            (b != FLOAT_MISSING && b != FLOAT_VECTOR_END).then(|| f32::from_le_bytes(raw) as f64)
                        } else {
                            let v = i32::from_le_bytes(raw);
                            (v != INT_MISSING && v != INT_VECTOR_END).then_some(v as f64)
                        };
                        if let Some(nv) = new {
                            any_valid = true;
                            acc[d0][i] = Some(acc[d0][i].map_or(nv, |o| if p.typ == tiledb::TYPE_FLOAT32 { (o as f32 + nv as f32) as f64 } else { o + nv }));
                        }
                    }
                }
            }
            if any_valid {
                let mut s = format!("{}=", p.vcf_name);
                for (i, e) in acc.iter().enumerate() {
                    if i > 0 {
                        s.push_str(&p.delims.0);
                    }
                    for (j, v) in e.iter().enumerate() {
                        if j > 0 {
                            s.push_str(&p.delims.1);
                        }
                        if let Some(v) = v {
                            if p.typ == tiledb::TYPE_FLOAT32 {
                                s.push_str(&format!("{v:.3}"));
                            } else {
                                s.push_str(&(*v as i64).to_string());
                            }
                        }
                    }
                }
                info.push(s);
            }
        }

        // FORMAT
        let n_rows = self.calls.len();
        let mut keys: Vec<&str> = Vec::new();
        let mut columns: Vec<Vec<String>> = Vec::new();
        let (mut dp_info, mut dp_format, mut min_dp): (Option<Vec<Option<i32>>>, Option<Vec<Option<i32>>>, Option<Vec<Option<i32>>>) = (None, None, None);
        for (pi, p) in plans.iter().enumerate() {
            if p.kind == Kind::Info || !rows.iter().any(|&r| self.calls[r].vals[pi].valid()) {
                continue;
            }
            let first_int = |st: &State| -> Vec<Option<i32>> {
                (0..n_rows)
                    .map(|r| match &st.calls[r] {
                        c if c.valid => match &c.vals[pi] {
                            Val::I(v) => v.first().copied().filter(|&x| x != INT_MISSING && x != INT_VECTOR_END),
                            _ => None,
                        },
                        _ => None,
                    })
                    .collect()
            };
            match p.kind {
                Kind::DpInfo => {
                    dp_info = Some(first_int(self));
                    continue;
                }
                Kind::DpFormat => {
                    dp_format = Some(first_int(self));
                    continue;
                }
                Kind::MinDp => min_dp = Some(first_int(self)),
                _ => {}
            }
            let mut col: Vec<String> = Vec::with_capacity(n_rows);
            for r in 0..n_rows {
                let c = &self.calls[r];
                let v = if c.valid { remapped(p, r, &c.vals[pi])? } else { Val::None };
                col.push(match (&v, p.kind) {
                    (Val::None, _) => ".".into(),
                    (Val::I(g), Kind::Gt) if p.len == Len::PP => {
                        // genotypes are not called: every allele is '.', the phasing is kept
                        let mut s = String::new();
                        let mut k = 0;
                        while k < g.len() {
                            if g[k] == INT_VECTOR_END {
                                break;
                            }
                            if k > 0 {
                                s.push(if g[k - 1] > 0 { '|' } else { '/' });
                            }
                            s.push('.');
                            k += 2;
                        }
                        if s.is_empty() { ".".into() } else { s }
                    }
                    (Val::I(g), Kind::Gt) => {
                        let n = g.iter().take_while(|&&x| x != INT_VECTOR_END).count().max(1);
                        vec!["."; n].join("/")
                    }
                    (Val::I(x), _) => {
                        let mut s = String::new();
                        for (i, v) in x.iter().enumerate() {
                            if *v == INT_VECTOR_END {
                                break;
                            }
                            if i > 0 {
                                s.push(',');
                            }
                            if *v == INT_MISSING { s.push('.') } else { s.push_str(&v.to_string()) }
                        }
                        if s.is_empty() { ".".into() } else { s }
                    }
                    (Val::F(x), _) => {
                        let mut s = String::new();
                        for (i, v) in x.iter().enumerate() {
                            if v.to_bits() == FLOAT_VECTOR_END {
                                break;
                            }
                            if i > 0 {
                                s.push(',');
                            }
                            if v.to_bits() == FLOAT_MISSING { s.push('.') } else { s.push_str(&format_float(*v)) }
                        }
                        if s.is_empty() { ".".into() } else { s }
                    }
                    (Val::S(x), _) => {
                        let t: Vec<u8> = x.iter().copied().take_while(|&b| b != 0).collect();
                        if t.is_empty() { ".".into() } else { String::from_utf8_lossy(&t).into_owned() }
                    }
                    (Val::TwoD(_), _) => return Err(format!("{}: a two-dimensional FORMAT field is not supported", p.vcf_name)),
                });
            }
            if p.kind == Kind::Gt {
                keys.insert(0, &p.vcf_name);
                columns.insert(0, col);
            } else {
                keys.push(&p.vcf_name);
                columns.push(col);
            }
        }
        if dp_info.is_some() || dp_format.is_some() {
            let mut sum: i64 = 0;
            let mut any_format = false;
            let mut col = Vec::with_capacity(n_rows);
            for r in 0..n_rows {
                let f = dp_format.as_ref().and_then(|v| v[r]);
                let i = dp_info.as_ref().and_then(|v| v[r]).or_else(|| min_dp.as_ref().and_then(|v| v[r])).or(f);
                any_format |= f.is_some();
                sum += i.unwrap_or(0) as i64;
                col.push(f.map_or(".".to_string(), |v| v.to_string()));
            }
            if any_format {
                keys.push("DP");
                columns.push(col);
            }
            if sum > 0 && !reference_block_only {
                info.push(format!("DP={sum}"));
            }
        }
        if info.is_empty() {
            line.push('.');
        } else {
            line.push_str(&info.join(";"));
        }
        if !keys.is_empty() {
            line.push('\t');
            line.push_str(&keys.join(":"));
            for r in 0..n_rows {
                line.push('\t');
                for (i, col) in columns.iter().enumerate() {
                    if i > 0 {
                        line.push(':');
                    }
                    line.push_str(&col[r]);
                }
            }
        }
        emit(Record { contig, start: pos + 1, end: if end > begin { vcf_end } else { pos + merged_ref.len() as i64 }, line })
    }
}

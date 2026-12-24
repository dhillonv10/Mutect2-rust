//! VCF records as htsjdk decodes and writes them again (`VCFCodec` -> `VariantContext` -> `VCFEncoder`), for the
//! workflow tools that rewrite VCFs (`MergeVcfs`, `LiftoverVcf`, `VariantFiltration`, `LeftAlignAndTrimVariants`,
//! `SelectVariants`).
//!
//! What a round trip through htsjdk changes: alleles are upper-cased, QUAL is printed with two decimals (`.00`
//! dropped), filters are sorted, INFO keys are sorted, and - only when a tool builds new genotypes - the FORMAT
//! keys are sorted (GT first) and trailing missing values are dropped. Untouched genotype columns are copied
//! verbatim (`LazyGenotypesContext`).

use crate::Res;
use m2_filter::vcf::{encode_info, is_symbolic, parse_java_double, InfoMeta, Record, VcfHeader};
use std::collections::HashMap;

/// Java `String.format("%.<decimals>f", x)`: the shortest decimal that round-trips, rounded half up.
pub fn java_fixed(x: f64, decimals: usize) -> String {
    if x.is_nan() {
        return "NaN".to_string();
    }
    if x.is_infinite() {
        return if x > 0.0 { "Infinity".to_string() } else { "-Infinity".to_string() };
    }
    let s = format!("{}", x.abs());
    let (int, frac) = s.split_once('.').unwrap_or((&s, ""));
    let mut digits: Vec<u8> = int.bytes().chain(frac.bytes().take(decimals)).map(|b| b - b'0').collect();
    while digits.len() < int.len() + decimals {
        digits.push(0);
    }
    if frac.len() > decimals && frac.as_bytes()[decimals] >= b'5' {
        let mut i = digits.len();
        loop {
            if i == 0 {
                digits.insert(0, 1);
                break;
            }
            i -= 1;
            if digits[i] == 9 {
                digits[i] = 0;
            } else {
                digits[i] += 1;
                break;
            }
        }
    }
    let int_len = digits.len() - decimals;
    let mut out = String::new();
    if x.is_sign_negative() {
        out.push('-');
    }
    out.extend(digits[..int_len].iter().map(|d| (d + b'0') as char));
    if decimals > 0 {
        out.push('.');
        out.extend(digits[int_len..].iter().map(|d| (d + b'0') as char));
    }
    out
}

/// The QUAL column after `AbstractVCFCodec.parseQual` and `VCFEncoder.formatQualValue`.
pub fn qual_string(col: &str) -> Res<String> {
    Ok(match parse_qual(col)? {
        None => ".".to_string(),
        Some(log10_p_error) => format_qual(log10_p_error),
    })
}

/// `AbstractVCFCodec.parseQual`: log10 of the error probability, `None` for a missing QUAL.
pub fn parse_qual(col: &str) -> Res<Option<f64>> {
    if col == "." {
        return Ok(None);
    }
    let v = parse_java_double(col).ok_or_else(|| format!("bad QUAL '{col}'"))?;
    if v < 0.0 && (v - -1.0).abs() < 0.1 {
        return Ok(None);
    }
    Ok(Some(v / -10.0))
}

/// `VCFEncoder.formatQualValue(vc.getPhredScaledQual())`
pub fn format_qual(log10_p_error: f64) -> String {
    let s = java_fixed(log10_p_error * -10.0 + 0.0, 2);
    s.strip_suffix(".00").map(str::to_string).unwrap_or(s)
}

/// Site filters as `VariantContext` holds them: `None` = filters not applied (`.`), `Some([])` = PASS.
pub type Filters = Option<Vec<String>>;

/// `AbstractVCFCodec.parseFilters` (VCF 4): the set, in order of appearance.
pub fn decode_filters(col: &str) -> Filters {
    match col {
        "." | "" => None,
        "PASS" => Some(Vec::new()),
        s => {
            let mut v: Vec<String> = Vec::new();
            for f in s.split(';') {
                if !v.iter().any(|x| x == f) {
                    v.push(f.to_string());
                }
            }
            Some(v)
        }
    }
}

/// `VCFEncoder.getFilterString`: the filters sorted.
pub fn filter_string(f: &Filters) -> String {
    match f {
        None => ".".to_string(),
        Some(v) if v.is_empty() => "PASS".to_string(),
        Some(v) => {
            let mut s: Vec<&str> = v.iter().map(String::as_str).collect();
            s.sort_by(|a, b| java_cmp(a, b));
            s.join(";")
        }
    }
}

/// `String.compareTo`: UTF-16 code unit order.
pub fn java_cmp(a: &str, b: &str) -> std::cmp::Ordering {
    if a.is_ascii() && b.is_ascii() {
        a.as_bytes().cmp(b.as_bytes())
    } else {
        a.encode_utf16().cmp(b.encode_utf16())
    }
}

/// One genotype as `AbstractVCFCodec.createGenotypeMap` decodes it.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Geno {
    /// GT allele indices (`None` = no-call); empty when the record has no GT
    pub alleles: Vec<Option<usize>>,
    pub phased: bool,
    pub gq: Option<i32>,
    pub dp: Option<i32>,
    pub ad: Option<Vec<i32>>,
    pub pl: Option<Vec<i32>>,
    /// FT (`None`: PASS or missing)
    pub filters: Option<String>,
    /// the other FORMAT fields with non-missing values
    pub attrs: Vec<(String, String)>,
}

impl Geno {
    pub fn attr(&self, key: &str) -> Option<&str> {
        self.attrs.iter().find(|(k, _)| k == key).map(|(_, v)| v.as_str())
    }
    pub fn set_attr(&mut self, key: &str, value: String) {
        match self.attrs.iter_mut().find(|(k, _)| k == key) {
            Some(e) => e.1 = value,
            None => self.attrs.push((key.to_string(), value)),
        }
    }
    pub fn remove_attr(&mut self, key: &str) {
        self.attrs.retain(|(k, _)| k != key);
    }
    /// `Genotype.isCalled`: at least one allele and none of them a no-call
    pub fn is_called(&self) -> bool {
        !self.alleles.is_empty() && self.alleles.iter().all(|a| a.is_some())
    }
    pub fn is_no_call(&self) -> bool {
        !self.alleles.is_empty() && self.alleles.iter().all(|a| a.is_none())
    }
    pub fn is_hom_ref(&self) -> bool {
        self.is_called() && self.alleles.iter().all(|a| *a == Some(0))
    }
    pub fn is_hom(&self) -> bool {
        self.is_called() && self.alleles.iter().all(|a| *a == self.alleles[0])
    }
    pub fn is_hom_var(&self) -> bool {
        self.is_hom() && self.alleles[0] != Some(0)
    }
    pub fn is_het(&self) -> bool {
        self.is_called() && !self.is_hom()
    }
    pub fn is_mixed(&self) -> bool {
        self.alleles.iter().any(|a| a.is_none()) && self.alleles.iter().any(|a| a.is_some())
    }
}

fn decode_ints(s: &str, what: &str, at: &str) -> Res<Vec<i32>> {
    s.split(',').map(|t| t.parse::<i32>().map_err(|_| format!("bad {what} '{s}' at {at}").into())).collect()
}

/// Decodes the genotype columns (`cols[8..]`) of a record.
pub fn decode_genotypes(cols: &[String], n_alleles: usize, n_samples: usize) -> Res<Vec<Geno>> {
    let at = format!("{}:{}", cols[0], cols[1]);
    if cols.len() <= 8 {
        return Ok(Vec::new());
    }
    if cols.len() - 9 != n_samples {
        return Err(format!("there are {} genotypes while the header requires that {n_samples} genotypes be present for all records at {at}", cols.len() - 9).into());
    }
    let keys: Vec<&str> = if cols[8].is_empty() { Vec::new() } else { cols[8].split(':').collect() };
    let mut out = Vec::with_capacity(n_samples);
    for col in &cols[9..] {
        let values: Vec<&str> = col.split(':').collect();
        if keys.len() < values.len() {
            return Err(format!("There are too many keys for the sample, keys = {}, values = {col} at {at}", cols[8]).into());
        }
        let mut g = Geno::default();
        let mut pl_set = false;
        let mut gt_at: Option<usize> = None;
        for (i, key) in keys.iter().enumerate() {
            let missing = i >= values.len();
            if *key == "GT" {
                gt_at = Some(i);
            } else if missing {
            } else if *key == "FT" {
                // parseFilters: "." and PASS are no filters
                if !matches!(values[i], "." | "PASS" | "") {
                    g.filters = Some(decode_filters(values[i]).unwrap_or_default().join(";"));
                }
            } else if values[i] == "." {
            } else if *key == "GQ" {
                if values[i] != "-1" {
                    let v = parse_java_double(values[i]).ok_or_else(|| format!("bad GQ '{}' at {at}", values[i]))?;
                    g.gq = Some(m2_math::mathutils::java_math_round(v) as i32);
                }
            } else if *key == "AD" {
                g.ad = Some(decode_ints(values[i], "AD", &at)?);
            } else if *key == "PL" {
                g.pl = Some(decode_ints(values[i], "PL", &at)?);
                pl_set = true;
            } else if *key == "GL" {
                if !pl_set {
                    return Err(format!("the GL field (at {at}) is not supported: convert it to PL").into());
                }
            } else if *key == "DP" {
                g.dp = Some(values[i].parse::<i32>().map_err(|_| format!("bad DP '{}' at {at}", values[i]))?);
            } else {
                g.attrs.push((key.to_string(), values[i].to_string()));
            }
        }
        if let Some(i) = gt_at {
            if i > 0 {
                return Err(format!("Saw GT field at position {i}, but it must be at the first position for genotypes when present ({at})").into());
            }
            let v = values.first().copied().unwrap_or(".");
            for tok in v.split(['/', '|']) {
                if tok == "." || tok.is_empty() {
                    g.alleles.push(None);
                } else {
                    let idx: usize = tok.parse().map_err(|_| format!("bad GT '{v}' at {at}"))?;
                    if idx >= n_alleles {
                        return Err(format!("GT allele index {idx} out of range at {at}").into());
                    }
                    g.alleles.push(Some(idx));
                }
            }
            g.phased = v.contains('|');
        }
        out.push(g);
    }
    Ok(out)
}

/// `VariantContext.calcVCFGenotypeKeys` and `VCFEncoder.appendGenotypeData`: FORMAT and the sample columns,
/// tab-separated; `None` when there is nothing to write (no samples).
pub fn encode_genotypes(genos: &[Geno]) -> Res<Option<String>> {
    if genos.is_empty() {
        return Ok(None);
    }
    let mut keys: Vec<&str> = Vec::new();
    let add = |k: &'static str, keys: &mut Vec<&str>| {
        if !keys.contains(&k) {
            keys.push(k)
        }
    };
    let mut saw_gt = false;
    for g in genos {
        for (k, _) in &g.attrs {
            if !keys.contains(&k.as_str()) {
                keys.push(k.as_str());
            }
        }
        saw_gt |= !g.alleles.is_empty();
    }
    for g in genos {
        if g.gq.is_some() { add("GQ", &mut keys) }
        if g.dp.is_some() { add("DP", &mut keys) }
        if g.ad.is_some() { add("AD", &mut keys) }
        if g.pl.is_some() { add("PL", &mut keys) }
        if g.filters.is_some() { add("FT", &mut keys) }
    }
    keys.sort_by(|a, b| java_cmp(a, b));
    if saw_gt || keys.is_empty() {
        keys.insert(0, "GT");
    }
    let ints = |v: &Option<Vec<i32>>| match v {
        None => ".".to_string(),
        Some(v) => v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","),
    };
    let mut out = keys.join(":");
    for g in genos {
        out.push('\t');
        let mut fields: Vec<String> = Vec::with_capacity(keys.len());
        let mut gt = String::new();
        for k in &keys {
            match *k {
                "GT" => {
                    if g.alleles.is_empty() {
                        return Err("GTs cannot be missing for some samples if they are available for others in the record".into());
                    }
                    let sep = if g.phased { "|" } else { "/" };
                    gt = g.alleles.iter().map(|a| a.map_or(".".to_string(), |i| i.to_string())).collect::<Vec<_>>().join(sep);
                }
                "FT" => fields.push(g.filters.clone().unwrap_or_else(|| "PASS".to_string())),
                // IntGenotypeFieldAccessors.GQAccessor: at most 99
                "GQ" => fields.push(g.gq.map_or(".".to_string(), |v| v.min(99).to_string())),
                "DP" => fields.push(g.dp.map_or(".".to_string(), |v| v.to_string())),
                "AD" => fields.push(ints(&g.ad)),
                "PL" => fields.push(ints(&g.pl)),
                k => fields.push(g.attr(k).unwrap_or(".").to_string()),
            }
        }
        while fields.last().is_some_and(|f| f == ".") {
            fields.pop();
        }
        let has_gt = keys[0] == "GT";
        if has_gt {
            out.push_str(&gt);
        }
        for (i, f) in fields.iter().enumerate() {
            if i > 0 || has_gt {
                out.push(':');
            }
            out.push_str(f);
        }
    }
    Ok(Some(out))
}

/// The genotype columns of a site.
#[derive(Clone, Debug, PartialEq)]
pub enum Genos {
    /// no sample columns
    None,
    /// untouched: FORMAT and the sample columns as read
    Raw(String),
    /// built by a tool
    Decoded(Vec<Geno>),
}

/// A variant a tool can change, and write as htsjdk would.
#[derive(Clone, Debug)]
pub struct Site {
    pub contig: String,
    pub pos: i64,
    pub id: String,
    /// reference first; non-symbolic alleles upper-cased
    pub alleles: Vec<String>,
    /// log10 of the error probability
    pub qual: Option<f64>,
    pub filters: Filters,
    pub info: Vec<(String, Option<String>)>,
    pub genotypes: Genos,
}

impl Site {
    /// `samples`: the samples of the header the record was read with. htsjdk keeps the genotype columns as text
    /// only when those names are sorted; otherwise it decodes them at once (`AbstractVCFCodec`), and they are
    /// written re-encoded.
    pub fn from_record(r: &Record, samples: &[String]) -> Res<Site> {
        let mut site = Self::lazy_from_record(r)?;
        if !samples.windows(2).all(|w| java_cmp(&w[0], &w[1]) != std::cmp::Ordering::Greater) && r.cols.len() > 8 {
            site.decode_genotypes(samples.len())?;
        }
        Ok(site)
    }

    fn lazy_from_record(r: &Record) -> Res<Site> {
        Ok(Site {
            contig: r.contig.clone(),
            pos: r.pos,
            id: r.cols[2].clone(),
            alleles: r.alleles.clone(),
            qual: parse_qual(&r.cols[5])?,
            filters: decode_filters(&r.cols[6]),
            info: r.info.clone(),
            genotypes: if r.cols.len() > 8 { Genos::Raw(r.cols[8..].join("\t")) } else { Genos::None },
        })
    }

    /// `VariantContext.getEnd()`: the END attribute of a symbolic record, else start + reference length - 1.
    pub fn end(&self) -> i64 {
        if let Some(Some(e)) = self.info.iter().find(|(k, _)| k == "END").map(|(_, v)| v) {
            if let Ok(e) = e.parse::<i64>() {
                if self.alleles.iter().skip(1).any(|a| is_symbolic(a)) || self.alleles.len() == 1 {
                    return e;
                }
            }
        }
        self.pos + self.alleles[0].len() as i64 - 1
    }

    pub fn attr(&self, key: &str) -> Option<&str> {
        self.info.iter().find(|(k, _)| k == key).and_then(|(_, v)| v.as_deref())
    }
    pub fn has_attr(&self, key: &str) -> bool {
        self.info.iter().any(|(k, _)| k == key)
    }
    pub fn set_attr(&mut self, key: &str, value: String) {
        match self.info.iter_mut().find(|(k, _)| k == key) {
            Some(e) => e.1 = Some(value),
            None => self.info.push((key.to_string(), Some(value))),
        }
    }
    pub fn remove_attr(&mut self, key: &str) {
        self.info.retain(|(k, _)| k != key);
    }
    pub fn is_filtered(&self) -> bool {
        self.filters.as_ref().is_some_and(|f| !f.is_empty())
    }

    /// Decoded genotypes in another sample order (`order[i]`: the index of the sample written at column i);
    /// genotype columns kept as text stay as they are.
    pub fn reorder_samples(&mut self, order: &[usize]) {
        if let Genos::Decoded(g) = &self.genotypes {
            if g.len() == order.len() {
                self.genotypes = Genos::Decoded(order.iter().map(|&i| g[i].clone()).collect());
            }
        }
    }

    /// Decodes the genotypes in place (a tool is about to change them) and returns them.
    pub fn decode_genotypes(&mut self, n_samples: usize) -> Res<&mut Vec<Geno>> {
        if let Genos::Raw(raw) = &self.genotypes {
            let mut cols: Vec<String> = vec![self.contig.clone(), self.pos.to_string(), String::new(), String::new(), String::new(), String::new(), String::new(), String::new()];
            cols.extend(raw.split('\t').map(str::to_string));
            self.genotypes = Genos::Decoded(decode_genotypes(&cols, self.alleles.len(), n_samples)?);
        } else if self.genotypes == Genos::None {
            self.genotypes = Genos::Decoded(Vec::new());
        }
        match &mut self.genotypes {
            Genos::Decoded(g) => Ok(g),
            _ => unreachable!(),
        }
    }

    /// The decoded genotypes without changing how the site is written.
    pub fn genotypes_view(&self, n_samples: usize) -> Res<Vec<Geno>> {
        match &self.genotypes {
            Genos::None => Ok(Vec::new()),
            Genos::Decoded(g) => Ok(g.clone()),
            Genos::Raw(raw) => {
                let mut cols: Vec<String> = vec![self.contig.clone(), self.pos.to_string(), String::new(), String::new(), String::new(), String::new(), String::new(), String::new()];
                cols.extend(raw.split('\t').map(str::to_string));
                decode_genotypes(&cols, self.alleles.len(), n_samples)
            }
        }
    }

    /// `VCFEncoder.encode`
    pub fn to_line(&self, header_info: &HashMap<String, InfoMeta>) -> Res<String> {
        let mut s = String::with_capacity(256);
        s.push_str(&self.contig);
        s.push('\t');
        s.push_str(&self.pos.to_string());
        s.push('\t');
        s.push_str(&self.id);
        s.push('\t');
        s.push_str(&self.alleles[0]);
        s.push('\t');
        if self.alleles.len() > 1 {
            s.push_str(&self.alleles[1..].join(","));
        } else {
            s.push('.');
        }
        s.push('\t');
        match self.qual {
            None => s.push('.'),
            Some(q) => s.push_str(&format_qual(q)),
        }
        s.push('\t');
        s.push_str(&filter_string(&self.filters));
        s.push('\t');
        s.push_str(&encode_info(&self.info, header_info));
        match &self.genotypes {
            Genos::None => {}
            Genos::Raw(raw) => {
                s.push('\t');
                s.push_str(raw);
            }
            Genos::Decoded(g) => {
                if let Some(enc) = encode_genotypes(g)? {
                    s.push('\t');
                    s.push_str(&enc);
                }
            }
        }
        Ok(s)
    }
}

/// The line htsjdk writes for a record it only decoded (no tool changed it).
pub fn roundtrip_line(r: &Record, header: &VcfHeader) -> Res<String> {
    Site::from_record(r, &header.samples)?.to_line(&header.info)
}

/// `VCFHeader.getSampleNamesInOrder`: the indices of the samples in sorted order.
pub fn sorted_sample_order(samples: &[String]) -> Vec<usize> {
    let mut order: Vec<usize> = (0..samples.len()).collect();
    order.sort_by(|&x, &y| java_cmp(&samples[x], &samples[y]));
    order
}

/// A `#CHROM` line with other samples.
pub fn chrom_line_with(chrom_line: &str, samples: &[&String]) -> String {
    let mut l = chrom_line.split('\t').take(if samples.is_empty() { 8 } else { 9 }).collect::<Vec<_>>().join("\t");
    for s in samples {
        l.push('\t');
        l.push_str(s);
    }
    l
}

/// A quoted header value as `VCFHeaderLine.toStringEncoding` writes it: htsjdk puts a backslash before every
/// `"` that follows a character other than a backslash (regex `([^\\])"`, matches not overlapping).
pub fn escape_quotes(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    // the previous character, unless it was the quote of the previous match (a match consumes two characters)
    let mut prev: Option<char> = None;
    for c in s.chars() {
        if c == '"' && prev.is_some_and(|p| p != '\\') {
            out.push('\\');
            out.push(c);
            prev = None;
        } else {
            out.push(c);
            prev = Some(c);
        }
    }
    out
}

/// `##FILTER=<ID=..,Description="..">`
pub fn filter_header_line(id: &str, description: &str) -> String {
    format!("##FILTER=<ID={id},Description=\"{}\">", escape_quotes(description))
}

/// The `ID` of a structured header line (`##KEY=<ID=x,...>`).
pub fn header_line_id(line: &str) -> Option<&str> {
    let rest = line.split_once("=<")?.1;
    let id = rest.strip_prefix("ID=")?;
    Some(id.split([',', '>']).next().unwrap_or(id))
}

/// The key of a header line (`##KEY=...`).
pub fn header_line_key(line: &str) -> &str {
    line.trim_start_matches('#').split('=').next().unwrap_or("")
}

/// Contig names and lengths of the `##contig` lines.
pub fn contig_dictionary(meta_lines: &[String]) -> Vec<(String, Option<i64>)> {
    meta_lines
        .iter()
        .filter(|l| l.starts_with("##contig=<"))
        .filter_map(|l| {
            let field = |k: &str| l.trim_end_matches('>').split(['<', ',']).find_map(|f| f.strip_prefix(k));
            Some((field("ID=")?.to_string(), field("length=").and_then(|x| x.parse().ok())))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn qual_and_filters() {
        assert_eq!(qual_string(".").unwrap(), ".");
        assert_eq!(qual_string("30").unwrap(), "30");
        assert_eq!(qual_string("30.5").unwrap(), "30.50");
        assert_eq!(qual_string("1234.567").unwrap(), "1234.57");
        assert_eq!(qual_string("0.125").unwrap(), "0.13");
        assert_eq!(qual_string("-1").unwrap(), ".");
        assert_eq!(java_fixed(9.999, 2), "10.00");
        assert_eq!(java_fixed(-0.004, 2), "-0.00");
        assert_eq!(filter_string(&decode_filters("weak_evidence;base_qual;weak_evidence")), "base_qual;weak_evidence");
        assert_eq!(filter_string(&decode_filters("PASS")), "PASS");
        assert_eq!(filter_string(&decode_filters(".")), ".");
    }

    #[test]
    fn genotype_round_trip() {
        let cols: Vec<String> = "chrM\t5\t.\tA\tG,T\t.\t.\t.\tGT:AD:AF:DP:FT:ZZ\t0/1/2:10,5,2:0.3,0.1:17:lowAF:.\t0|1:.:.:.".split('\t').map(str::to_string).collect();
        let g = decode_genotypes(&cols, 3, 2).unwrap();
        assert_eq!(g[0].alleles, vec![Some(0), Some(1), Some(2)]);
        assert_eq!(g[0].ad, Some(vec![10, 5, 2]));
        assert_eq!(g[0].filters.as_deref(), Some("lowAF"));
        assert!(g[1].phased);
        assert_eq!(encode_genotypes(&g).unwrap().unwrap(), "GT:AD:AF:DP:FT\t0/1/2:10,5,2:0.3,0.1:17:lowAF\t0|1:.:.:.:PASS");
    }
}

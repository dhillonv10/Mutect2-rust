//! `LeftAlignAndTrimVariants` (GATK 4.6.1.0): left-aligns indels against the reference, trims the bases common
//! to all alleles, and splits multi-allelic records (`--split-multi-allelics`) into biallelic ones — the somatic
//! split for records with FORMAT/AF (Mutect2 output), the genotype-subsetting split for the others.

use crate::variant_filtration::{chromosome_counts, trim_amounts, CHROMOSOME_COUNT_LINES};
use crate::vcfrt::{Geno, Genos, Site};
use crate::vjexl::{genotype_type_name, variant_type_name};
use crate::Res;
use m2_active::reference::Reference;
use m2_filter::vcf::{merged_sorted_header, VcfFile, VcfHeader};
use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

const ORIGINAL_LINES: [&str; 3] = [
    "##INFO=<ID=AC_Orig,Number=A,Type=Integer,Description=\"Original AC\">",
    "##INFO=<ID=AF_Orig,Number=A,Type=Float,Description=\"Original AF\">",
    "##INFO=<ID=AN_Orig,Number=1,Type=Integer,Description=\"Original AN\">",
];

#[derive(Clone, Debug)]
pub struct LaArgs {
    pub split_multi_allelics: bool,
    pub dont_trim_alleles: bool,
    pub keep_original_ac: bool,
    pub max_indel_length: i64,
    pub max_leading_bases: i64,
    /// `--suppress-reference-path`: the `##reference` line holds the file name without its extension
    pub suppress_reference_path: bool,
    pub tool_header_lines: Vec<String>,
}

impl Default for LaArgs {
    fn default() -> Self {
        LaArgs { split_multi_allelics: false, dont_trim_alleles: false, keep_original_ac: false, max_indel_length: 200, max_leading_bases: 1000, suppress_reference_path: false, tool_header_lines: Vec::new() }
    }
}

/// `Number` of an INFO or FORMAT header line
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Count {
    A,
    R,
    Other,
}

/// `Number=` of every `##<kind>=<ID=..>` line.
pub fn header_counts(lines: &[String], kind: &str) -> HashMap<String, Count> {
    let prefix = format!("##{kind}=<");
    let mut out = HashMap::new();
    for l in lines {
        let Some(body) = l.strip_prefix(&prefix) else { continue };
        let field = |k: &str| body.split(',').find_map(|f| f.strip_prefix(k));
        if let Some(id) = field("ID=") {
            let c = match field("Number=") {
                Some("A") => Count::A,
                Some("R") => Count::R,
                _ => Count::Other,
            };
            out.entry(id.trim_end_matches('>').to_string()).or_insert(c);
        }
    }
    out
}

/// `##contig` lines of a reference as `VcfUtils.updateHeaderContigLines` writes them, and the `##reference` line.
pub fn reference_header_lines(reference: &Reference, suppress_path: bool) -> Vec<String> {
    let path = reference.path();
    let name = path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
    let dict = reference.dict();
    let mut lines: Vec<String> = dict.names.iter().zip(&dict.lengths).map(|(n, l)| format!("##contig=<ID={n},length={l},assembly={name}>")).collect();
    let value = if suppress_path {
        match name.rfind('.') {
            Some(i) => name[..i].to_string(),
            None => name.clone(),
        }
    } else {
        let abs = std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf());
        format!("file://{}", abs.to_string_lossy())
    };
    lines.push(format!("##reference={value}"));
    lines
}

/// `Arrays.hashCode(bases) * 31 + Boolean.hashCode(isRef)` of an htsjdk allele
fn allele_hash(bases: &str, is_ref: bool) -> i32 {
    let mut h: i32 = 1;
    for &b in bases.as_bytes() {
        h = h.wrapping_mul(31).wrapping_add(b as i8 as i32);
    }
    h.wrapping_mul(31).wrapping_add(if is_ref { 1231 } else { 1237 })
}

fn split_list(v: &Option<String>) -> Vec<String> {
    match v {
        None => vec!["true".to_string()],
        Some(s) => s.split(',').map(str::to_string).collect(),
    }
}

struct Tool<'a> {
    a: &'a LaArgs,
    info_counts: HashMap<String, Count>,
    format_counts: HashMap<String, Count>,
    n_samples: usize,
}

impl Tool<'_> {
    /// `GATKVariantContextUtils.trimAlleles(vc, false, true)` of a split record
    fn reverse_trim(site: &mut Site) {
        if let Some((fwd, rev)) = trim_amounts(&site.alleles, false, true) {
            let special = |a: &str| m2_filter::vcf::is_symbolic(a) || a == "*";
            for a in site.alleles.iter_mut().filter(|a| !special(a)) {
                *a = a[fwd..a.len() - rev].to_string();
            }
            site.pos += fwd as i64;
        }
    }

    /// `GATKVariantContextUtils.splitSomaticVariantContextToBiallelics(vc, false, header)`
    fn split_somatic(&self, vc: &Site, genos: &[Geno]) -> Res<Vec<Site>> {
        let at = format!("{}:{}", vc.contig, vc.pos);
        let n_alt = vc.alleles.len() - 1;
        // splitAttributesIntoPerAlleleLists
        let mut by_allele: Vec<Vec<(String, Option<String>)>> = vec![Vec::new(); n_alt];
        for (key, value) in &vc.info {
            if key == "AS_FilterStatus" || key == "AS_SB_TABLE" {
                continue;
            }
            let mut count = *self.info_counts.get(key).ok_or_else(|| format!("java.lang.NullPointerException: no INFO header line for {key} (at {at}); GATK fails here too"))?;
            if key == "RPA" {
                count = Count::R;
            }
            match count {
                Count::A => {
                    let attr = split_list(value);
                    if attr.len() != n_alt {
                        return Err(format!("java.lang.IllegalArgumentException: Incorrect attribute size for {key} (at {at})").into());
                    }
                    for (i, v) in attr.into_iter().enumerate() {
                        by_allele[i].push((key.clone(), Some(v)));
                    }
                }
                Count::R => {
                    let attr = split_list(value);
                    if attr.len() != n_alt + 1 {
                        return Err(format!("java.lang.IllegalArgumentException: Incorrect attribute size for {key} (at {at})").into());
                    }
                    for i in 1..attr.len() {
                        by_allele[i - 1].push((key.clone(), Some(format!("{},{}", attr[0], attr[i]))));
                    }
                }
                Count::Other => by_allele.iter_mut().for_each(|m| m.push((key.clone(), value.clone()))),
            }
        }
        // splitASSBTable
        if let Some(sb) = vc.attr("AS_SB_TABLE").filter(|s| !s.is_empty()) {
            let sbs: Vec<String> = sb
                .replace(['[', ']'], "")
                .split('|')
                .map(|fr| fr.split(',').map(|x| x.trim().parse::<i32>().map(|v| v.to_string())).collect::<Result<Vec<_>, _>>().map(|v| v.join(",")))
                .collect::<Result<Vec<_>, _>>()
                .map_err(|_| format!("java.lang.NumberFormatException: AS_SB_TABLE={sb} (at {at})"))?;
            for i in 1..sbs.len() {
                let m = by_allele.get_mut(i - 1).ok_or_else(|| format!("java.lang.IndexOutOfBoundsException: AS_SB_TABLE has more entries than alleles (at {at})"))?;
                m.push(("AS_SB_TABLE".to_string(), Some(format!("{}|{}", sbs[0], sbs[i]))));
            }
        }
        else {
            // `new IndexRange(1, 0)` in splitASSBTable
            return Err(format!("java.lang.IllegalArgumentException: the range size cannot be negative (a multi-allelic record with FORMAT/AF and without AS_SB_TABLE at {at}; GATK fails here too)").into());
        }
        // splitASFilters
        if let Some(f) = vc.attr("AS_FilterStatus") {
            let f = f.replace(['[', ']'], "");
            if !f.is_empty() {
                for (i, part) in f.split('|').enumerate() {
                    let m = by_allele.get_mut(i).ok_or_else(|| format!("java.lang.IndexOutOfBoundsException: AS_FilterStatus has more entries than alleles (at {at})"))?;
                    m.push(("AS_FilterStatus".to_string(), Some(part.to_string())));
                }
            }
        }
        let mut out = Vec::with_capacity(n_alt);
        for (i, attributes) in by_allele.into_iter().enumerate() {
            let idx = i + 1;
            let mut site = vc.clone();
            site.alleles = vec![vc.alleles[0].clone(), vc.alleles[idx].clone()];
            if let Some(Some(filters)) = attributes.iter().find(|(k, _)| k == "AS_FilterStatus").map(|(_, v)| v) {
                if !matches!(filters.as_str(), "" | "." | "SITE" | "PASS") {
                    let fs = site.filters.get_or_insert_with(Vec::new);
                    for f in filters.split(',') {
                        if !fs.iter().any(|x| x == f) {
                            fs.push(f.to_string());
                        }
                    }
                }
            }
            site.info = attributes;
            // AlleleSubsettingUtils.subsetSomaticAlleles
            let mut new_genos = Vec::with_capacity(genos.len());
            for g in genos {
                let mut ng = g.clone();
                ng.attrs.clear();
                ng.alleles = g.alleles.iter().map(|a| match a {
                    Some(0) => Some(0),
                    Some(x) if *x == idx => Some(1),
                    _ => None,
                }).collect();
                let ad = g.ad.as_ref().ok_or_else(|| format!("java.lang.NullPointerException: a genotype without AD at {at}; GATK fails here too"))?;
                ng.ad = Some([0, idx].iter().map(|&j| ad.get(j).copied().unwrap_or(0)).collect());
                for (key, value) in &g.attrs {
                    let count = *self.format_counts.get(key).ok_or_else(|| format!("java.lang.NullPointerException: no FORMAT header line for {key} (at {at}); GATK fails here too"))?;
                    let list: Vec<&str> = value.split(',').collect();
                    let pick = |j: usize, offset: usize| if j >= list.len() + offset { "." } else { list[j - offset] };
                    let new = match count {
                        Count::A => pick(idx, 1).to_string(),
                        Count::R => format!("{},{}", pick(0, 0), pick(idx, 0)),
                        Count::Other => value.clone(),
                    };
                    ng.attrs.push((key.clone(), new));
                }
                new_genos.push(ng);
            }
            site.genotypes = Genos::Decoded(new_genos);
            Self::reverse_trim(&mut site);
            out.push(site);
        }
        Ok(out)
    }

    /// `GATKVariantContextUtils.splitVariantContextToBiallelics(vc, false, BEST_MATCH_TO_ORIGINAL, keepOriginalChrCounts)`
    fn split_germline(&self, vc: &Site, genos: &[Geno]) -> Res<Vec<Site>> {
        let at = format!("{}:{}", vc.contig, vc.pos);
        let n_alleles = vc.alleles.len();
        // hasHetNonRef
        let no_call_mode = genos.iter().any(|g| genotype_type_name(g) == "HET" && g.alleles.len() >= 2 && g.alleles[0] != Some(0) && g.alleles[1] != Some(0));
        let mut out = Vec::with_capacity(n_alleles - 1);
        for idx in 1..n_alleles {
            let mut site = vc.clone();
            site.alleles = vec![vc.alleles[0].clone(), vc.alleles[idx].clone()];
            site.info.retain(|(k, _)| matches!(k.as_str(), "AC" | "AF" | "AN") && !no_call_mode);
            if !no_call_mode {
                // AlleleSubsettingUtils.addInfoFieldAnnotations
                if self.a.keep_original_ac {
                    let nth = |key: &str| -> Res<Option<String>> {
                        match vc.info.iter().find(|(k, _)| k == key) {
                            None => Ok(None),
                            Some((_, v)) => split_list(v).get(idx - 1).cloned().map(Some).ok_or_else(|| format!("java.lang.IndexOutOfBoundsException: {key} has no value for allele {idx} at {at}").into()),
                        }
                    };
                    if let Some(v) = nth("AC")? {
                        site.set_attr("AC_Orig", v);
                    }
                    if let Some(v) = nth("AF")? {
                        site.set_attr("AF_Orig", v);
                    }
                    if let Some((_, v)) = vc.info.iter().find(|(k, _)| k == "AN") {
                        site.info.retain(|(k, _)| k != "AN_Orig");
                        site.info.push(("AN_Orig".to_string(), v.clone()));
                    }
                }
                // calculateChromosomeCounts on the original genotypes with the two alleles kept
                let view: Vec<Geno> = genos
                    .iter()
                    .map(|g| {
                        let mut v = g.clone();
                        // an allele that is not kept still counts for AN: any index other than 0 and 1 stands for it
                        v.alleles = g.alleles.iter().map(|a| a.map(|x| if x == 0 { 0 } else if x == idx { 1 } else { usize::MAX })).collect();
                        v
                    })
                    .collect();
                chromosome_counts(&mut site, &view);
            }
            // AlleleSubsettingUtils.subsetAlleles(genotypes, 2, alleles, [ref, alt], null, method)
            let mut new_genos = Vec::with_capacity(genos.len());
            for g in genos {
                let ploidy = if g.alleles.is_empty() { 2 } else { g.alleles.len() };
                let mut new_pl: Option<Vec<f64>> = None;
                let mut new_log10_gq = f64::NEG_INFINITY;
                if let Some(pl) = &g.pl {
                    let (expected, picked): (usize, Vec<usize>) = match ploidy {
                        1 => (n_alleles, vec![0, idx]),
                        2 => (n_alleles * (n_alleles + 1) / 2, vec![0, idx * (idx + 1) / 2, idx * (idx + 1) / 2 + idx]),
                        p => return Err(format!("splitting a multi-allelic record with PL and ploidy {p} is not ported ({at})").into()),
                    };
                    if pl.len() == expected {
                        let mut l: Vec<f64> = picked.iter().map(|&i| pl[i] as f64 / -10.0).collect();
                        let max = l.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                        if max != 0.0 {
                            l.iter_mut().for_each(|x| *x -= max);
                        }
                        // the call is the first maximum; GQ from the best of the others
                        let best = l.iter().enumerate().fold(0, |b, (i, x)| if *x > l[b] { i } else { b });
                        let others = l.iter().enumerate().filter(|(i, _)| *i != best).map(|(_, x)| *x).fold(f64::NEG_INFINITY, f64::max);
                        let qual = l[best] - others;
                        new_log10_gq = if qual < 0.0 { f64::NAN } else { -qual };
                        new_pl = Some(l);
                    }
                } else if let Some(gq) = g.gq {
                    new_log10_gq = -0.1 * gq as f64;
                }
                let mut ng = g.clone();
                ng.attrs.retain(|(k, _)| !matches!(k.as_str(), "PP" | "GP" | "PG"));
                if ng.attrs.iter().any(|(k, _)| k == "SAC") {
                    return Err(format!("splitting a multi-allelic record with the SAC annotation is not ported ({at})").into());
                }
                ng.pl = None;
                ng.gq = None;
                if new_log10_gq != f64::NEG_INFINITY && g.gq.is_some() {
                    ng.gq = Some(m2_math::mathutils::java_math_round(new_log10_gq * -10.0) as i32);
                }
                if let Some(l) = &new_pl {
                    let adjust = l.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                    ng.pl = Some(l.iter().map(|x| m2_math::mathutils::java_math_round((-10.0 * (x - adjust)).min(i32::MAX as f64)) as i32).collect());
                }
                // GATKVariantContextUtils.makeGenotypeCall
                let kind = genotype_type_name(g);
                let no_calls = vec![None; g.alleles.len()];
                let mut done = false;
                if (kind == "HOM_REF" || kind == "NO_CALL") && g.gq == Some(0) {
                    ng.alleles = no_calls.clone();
                    if g.dp == Some(0) {
                        ng.pl = None;
                        ng.dp = None;
                        ng.ad = None;
                        ng.gq = None;
                        ng.attrs.clear();
                        done = true;
                    }
                }
                if !done {
                    if no_call_mode {
                        ng.alleles = no_calls;
                        ng.gq = None;
                        ng.ad = None;
                        ng.pl = None;
                        ng.attrs.clear();
                    } else if g.gq == Some(0) && g.pl.as_ref().is_none_or(|pl| pl.first() == Some(&0)) {
                        ng.alleles = no_calls;
                    } else {
                        // bestMatchToOriginalGT
                        ng.alleles = g.alleles.iter().map(|a| a.map(|x| if x == idx { 1 } else { 0 })).collect();
                    }
                    if let (Some(ad), true) = (&g.ad, ng.ad.is_some()) {
                        if ad.len() <= idx {
                            return Err(format!("java.lang.ArrayIndexOutOfBoundsException: AD has no value for allele {idx} at {at}").into());
                        }
                        ng.ad = Some(vec![ad[0], ad[idx]]);
                    }
                }
                new_genos.push(ng);
            }
            site.genotypes = Genos::Decoded(new_genos);
            Self::reverse_trim(&mut site);
            out.push(site);
        }
        Ok(out)
    }

    /// `GATKVariantContextUtils.leftAlignAndTrim`
    fn left_align(&self, vc: Site, contig_bases: &[u8], max_leading_bases: i64) -> Res<Site> {
        if variant_type_name(&vc.alleles) != "INDEL" || max_leading_bases <= 0 {
            return Ok(vc);
        }
        let trim = !self.a.dont_trim_alleles;
        let end = vc.end();
        let mut leading = max_leading_bases.min(10);
        loop {
            let ref_start = (vc.pos - leading).max(1);
            if end as usize > contig_bases.len() {
                return Err(format!("{}:{}: the variant ends after the end of the contig in the reference", vc.contig, vc.pos).into());
            }
            let prefix = &contig_bases[ref_start as usize - 1..vc.pos as usize - 1];
            let offset = prefix.len();
            let seqs: Vec<Vec<u8>> = vc.alleles.iter().map(|a| [prefix, a.as_bytes()].concat()).collect();
            let mut bounds: Vec<(usize, usize)> = vc.alleles.iter().map(|a| (offset + 1, offset + a.len())).collect();
            // AlignmentUtils.normalizeAlleles(sequences, bounds, maxShift = offset, trim)
            let (mut start_shift, mut end_shift) = (0i64, 0i64);
            let mut min_size = bounds.iter().map(|b| b.1 as i64 - b.0 as i64).min().unwrap();
            let last_same = |b: &[(usize, usize)]| b.iter().zip(&seqs).all(|(r, s)| s[r.1 - 1] == seqs[0][b[0].1 - 1]);
            let first_same = |b: &[(usize, usize)]| b.iter().zip(&seqs).all(|(r, s)| s[r.0] == seqs[0][b[0].0]);
            let next_left_same = |b: &[(usize, usize)]| b.iter().zip(&seqs).all(|(r, s)| s[r.0 - 1] == seqs[0][b[0].0 - 1]);
            while trim && min_size > 0 && last_same(&bounds) {
                bounds.iter_mut().for_each(|b| b.1 -= 1);
                min_size -= 1;
                end_shift += 1;
            }
            while trim && min_size > 0 && first_same(&bounds) {
                bounds.iter_mut().for_each(|b| b.0 += 1);
                min_size -= 1;
                start_shift -= 1;
            }
            while start_shift < offset as i64 && next_left_same(&bounds) && last_same(&bounds) {
                bounds.iter_mut().for_each(|b| {
                    b.0 -= 1;
                    b.1 -= 1;
                });
                start_shift += 1;
                end_shift += 1;
            }
            if start_shift == 0 && end_shift == 0 {
                return Ok(vc);
            }
            if start_shift == offset as i64 && leading < max_leading_bases {
                leading = (2 * leading).min(max_leading_bases);
                continue;
            }
            let new_alleles: Vec<String> = vc
                .alleles
                .iter()
                .zip(&seqs)
                .map(|(a, s)| String::from_utf8_lossy(&s[(offset as i64 - start_shift) as usize..(offset as i64 - end_shift) as usize + a.len()]).to_string())
                .collect();
            // the new alleles come out of a HashMap keyed by the old ones; the reference goes first
            let hashes: Vec<i32> = vc.alleles.iter().enumerate().map(|(i, a)| allele_hash(a, i == 0)).collect();
            let order = m2_genotype::ann_stats::java_hashmap_order(&hashes);
            let mut new_order: Vec<usize> = vec![0];
            new_order.extend(order.into_iter().filter(|&i| i != 0));
            // old index -> new index
            let mut index_of = vec![0usize; vc.alleles.len()];
            for (new, &old) in new_order.iter().enumerate() {
                index_of[old] = new;
            }
            let mut out = vc.clone();
            out.alleles = new_order.iter().map(|&i| new_alleles[i].clone()).collect();
            for (i, a) in out.alleles.iter().enumerate() {
                if out.alleles[..i].contains(a) {
                    return Err(format!("java.lang.IllegalArgumentException: Duplicate allele added to VariantContext: {a} (at {}:{}); GATK fails here too", vc.contig, vc.pos).into());
                }
            }
            out.pos = vc.pos - start_shift;
            let mut genos = vc.genotypes_view(self.n_samples)?;
            for g in &mut genos {
                g.alleles = g.alleles.iter().map(|a| a.map(|x| index_of[x])).collect();
            }
            out.genotypes = if genos.is_empty() { Genos::None } else { Genos::Decoded(genos) };
            return Ok(out);
        }
    }
}

#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct LaSummary {
    pub records_in: usize,
    pub records_out: usize,
    pub realigned: usize,
}

/// Runs the tool on the records of `input` that `traversed` selects.
pub fn run_left_align(input: &VcfFile, traversed: &dyn Fn(usize) -> bool, reference: &mut Reference, a: &LaArgs, out_vcf: &Path) -> Res<LaSummary> {
    // header: smartMergeHeaders of the input, the lines of the tool, the contig lines of the reference
    let merged = crate::merge_vcfs::smart_merge_headers(std::slice::from_ref(&input.header.meta_lines))?;
    let merged: Vec<String> = merged.into_iter().filter(|l| !l.starts_with("##contig=") && !l.starts_with("##reference=")).collect();
    let mut add: Vec<String> = a.tool_header_lines.clone();
    if a.split_multi_allelics {
        add.extend(CHROMOSOME_COUNT_LINES.iter().map(|s| s.to_string()));
    }
    if a.keep_original_ac {
        add.extend(ORIGINAL_LINES.iter().map(|s| s.to_string()));
    }
    add.extend(reference_header_lines(reference, a.suppress_reference_path));
    let lines = merged_sorted_header(&merged, &[], &add);
    let mut out_header = VcfHeader { meta_lines: lines.clone(), ..Default::default() };
    for l in &lines {
        out_header.parse_info_line(l);
    }
    // the samples of the output header are sorted (`VcfUtils.getSortedSampleSet`); records whose genotypes the
    // tool did not touch are written as read, in the order of the input, as GATK does
    let samples = &input.header.samples;
    let sample_order = crate::vcfrt::sorted_sample_order(samples);
    let chrom_line = crate::vcfrt::chrom_line_with(&input.header.chrom_line, &sample_order.iter().map(|&i| &samples[i]).collect::<Vec<_>>());
    let tool = Tool { a, info_counts: header_counts(&lines, "INFO"), format_counts: header_counts(&lines, "FORMAT"), n_samples: samples.len() };

    let mut w = crate::vcf_index::create_vcf(out_vcf, false).map_err(|e| format!("{}: {e}", out_vcf.display()))?;
    for l in &lines {
        writeln!(w, "{l}")?;
    }
    writeln!(w, "{chrom_line}")?;

    let mut summary = LaSummary::default();
    // contig and end of the variant written last
    let mut last: Option<(String, i64)> = None;
    let mut contig: Option<(String, std::sync::Arc<Vec<u8>>)> = None;
    for (i, r) in input.records.iter().enumerate() {
        if !traversed(i) {
            continue;
        }
        summary.records_in += 1;
        let mut vc = Site::from_record(r, &input.header.samples)?;
        let list: Vec<Site> = if a.split_multi_allelics {
            // GATK looks at the genotypes of every record here: htsjdk decodes them, and writes them re-encoded
            let genos = if matches!(vc.genotypes, Genos::None) { Vec::new() } else { vc.decode_genotypes(samples.len())?.clone() };
            let variant = vc.alleles.len() > 1;
            if genos.iter().any(|g| g.attrs.iter().any(|(k, _)| k == "AF")) {
                if !variant || vc.alleles.len() == 2 { vec![vc] } else { tool.split_somatic(&vc, &genos)? }
            } else if !variant {
                Vec::new()
            } else if vc.alleles.len() == 2 {
                vec![vc]
            } else {
                tool.split_germline(&vc, &genos)?
            }
        } else {
            vec![vc]
        };
        for split in list {
            let kind = variant_type_name(&split.alleles);
            let indel_length = if kind == "INDEL" || kind == "MIXED" {
                let len = |a: &str| if m2_filter::vcf::is_symbolic(a) { 0 } else { a.len() as i64 };
                split.alleles[1..].iter().map(|x| (len(x) - len(&split.alleles[0])).abs()).max().unwrap_or(0)
            } else {
                0
            };
            let written = if indel_length > a.max_indel_length {
                eprintln!("Indel is too long ({indel_length}) at position {}:{}; skipping that record. Set --max-indel-length >= {indel_length}", split.contig, split.pos);
                split
            } else {
                let distance = match &last {
                    Some((c, end)) if *c == split.contig => split.pos - end,
                    _ => i32::MAX as i64,
                };
                if contig.as_ref().is_none_or(|(c, _)| *c != split.contig) && kind == "INDEL" {
                    let tid = reference.dict().tid(&split.contig).ok_or_else(|| format!("A USER ERROR has occurred: contig {} of the variants is not in the reference", split.contig))?;
                    contig = Some((split.contig.clone(), reference.contig(tid).map_err(|e| e.to_string())?));
                }
                let bases: &[u8] = contig.as_ref().filter(|(c, _)| *c == split.contig).map(|(_, b)| b.as_slice()).unwrap_or(&[]);
                let before = (split.pos, split.alleles.clone());
                let aligned = tool.left_align(split, bases, a.max_leading_bases.min(distance - 1))?;
                summary.realigned += ((aligned.pos, &aligned.alleles) != (before.0, &before.1)) as usize;
                aligned
            };
            last = Some((written.contig.clone(), written.end()));
            let mut written = written;
            written.reorder_samples(&sample_order);
            writeln!(w, "{}", written.to_line(&out_header.info)?)?;
            summary.records_out += 1;
        }
    }
    w.flush()?;
    Ok(summary)
}

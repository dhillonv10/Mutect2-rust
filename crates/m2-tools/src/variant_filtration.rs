//! `VariantFiltration` (GATK 4.6.1.0): site filters from JEXL expressions, a mask (`--mask`), SNP clusters,
//! genotype filters, and the allele-specific mode the mitochondria pipeline uses (`--apply-allele-specific-filters`).

use crate::vcfrt::{self, Geno, Genos, Site};
use crate::vjexl::{self, Ctx, Expr};
use crate::Res;
use m2_filter::vcf::{merged_sorted_header, VcfFile, VcfHeader};
use std::collections::HashMap;
use std::io::Write;
use std::path::{Path, PathBuf};

pub const AS_FILTER_STATUS_KEY: &str = "AS_FilterStatus";
pub const SITE_LEVEL_FILTERS: &str = "SITE";
pub const CLUSTERED_SNP_FILTER_NAME: &str = "SnpCluster";
const AS_FILTER_STATUS_LINE: &str = "##INFO=<ID=AS_FilterStatus,Number=A,Type=String,Description=\"Filter status for each allele, as assessed by ApplyVQSR. Note that the VCF filter field will reflect the most lenient/sensitive status across all alleles.\">";
const FT_LINE: &str = "##FORMAT=<ID=FT,Number=.,Type=String,Description=\"Genotype-level filter\">";
pub const CHROMOSOME_COUNT_LINES: [&str; 3] = [
    "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes, for each ALT allele, in the same order as listed\">",
    "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency, for each ALT allele, in the same order as listed\">",
    "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">",
];

#[derive(Clone, Debug)]
pub struct VfArgs {
    /// `--filter-name` / `--filter-expression` pairs
    pub filters: Vec<(String, String)>,
    /// `--genotype-filter-name` / `--genotype-filter-expression` pairs
    pub genotype_filters: Vec<(String, String)>,
    pub cluster_size: i64,
    pub cluster_window: i64,
    pub mask: Option<PathBuf>,
    pub mask_extension: i64,
    pub mask_name: String,
    pub mask_description: Option<String>,
    pub filter_not_in_mask: bool,
    pub missing_values_evaluate_as_failing: bool,
    pub invalidate_previous_filters: bool,
    pub invert_filter_expression: bool,
    pub invert_genotype_filter_expression: bool,
    pub set_filtered_genotype_to_no_call: bool,
    pub apply_allele_specific_filters: bool,
    /// header lines of the tool (command line, `##source`)
    pub tool_header_lines: Vec<String>,
}

impl Default for VfArgs {
    fn default() -> Self {
        VfArgs {
            filters: Vec::new(),
            genotype_filters: Vec::new(),
            cluster_size: 3,
            cluster_window: 0,
            mask: None,
            mask_extension: 0,
            mask_name: "Mask".to_string(),
            mask_description: None,
            filter_not_in_mask: false,
            missing_values_evaluate_as_failing: false,
            invalidate_previous_filters: false,
            invert_filter_expression: false,
            invert_genotype_filter_expression: false,
            set_filtered_genotype_to_no_call: false,
            apply_allele_specific_filters: false,
            tool_header_lines: Vec::new(),
        }
    }
}

/// Intervals of a feature file by contig (1-based, inclusive), sorted by start.
#[derive(Default)]
pub struct FeatureSet {
    by_contig: HashMap<String, Vec<(i64, i64)>>,
}

impl FeatureSet {
    pub fn add(&mut self, contig: &str, start: i64, end: i64) {
        self.by_contig.entry(contig.to_string()).or_default().push((start, end));
    }
    pub fn finish(&mut self) {
        for v in self.by_contig.values_mut() {
            v.sort();
        }
    }
    /// The features overlapping `[start, end]`.
    pub fn overlapping(&self, contig: &str, start: i64, end: i64) -> impl Iterator<Item = &(i64, i64)> {
        self.by_contig.get(contig).into_iter().flat_map(move |v| v.iter().take_while(move |f| f.0 <= end).filter(move |f| f.1 >= start))
    }

    /// A mask: a BED file (`.bed`, also gzipped) or a VCF.
    pub fn read(path: &Path) -> Res<FeatureSet> {
        let name = path.to_string_lossy().to_ascii_lowercase();
        let name = name.trim_end_matches(".gz").trim_end_matches(".bgz");
        let mut set = FeatureSet::default();
        if name.ends_with(".vcf") {
            let f = m2_filter::vcf::read_vcf(path).map_err(|e| format!("{}: {e}", path.display()))?;
            for r in &f.records {
                set.add(&r.contig, r.pos, crate::vcfio::record_end(r.pos, r.reference(), &r.cols[7]));
            }
        } else if name.ends_with(".bed") {
            use std::io::BufRead;
            for line in crate::vcfio::open_text(path)?.lines() {
                let line = line?;
                let l = line.trim();
                if l.is_empty() || l.starts_with('#') || l.starts_with("track") || l.starts_with("browser") {
                    continue;
                }
                let t: Vec<&str> = l.split(['\t', ' ']).filter(|x| !x.is_empty()).collect();
                if t.len() < 2 {
                    continue;
                }
                let start: i64 = t[1].parse::<i64>().map_err(|_| format!("{}: bad BED start in line: {l}", path.display()))? + 1;
                let end: i64 = match t.get(2) {
                    Some(e) => e.parse().map_err(|_| format!("{}: bad BED end in line: {l}", path.display()))?,
                    None => start,
                };
                set.add(t[0], start, end);
            }
        } else {
            return Err(format!("A USER ERROR has occurred: Cannot read {} because no suitable codecs found (the port reads .bed and .vcf masks)", path.display()).into());
        }
        set.finish();
        Ok(set)
    }
}

/// `GATKVariantContextUtils.trimAlleles(vc, trimForward, trimReverse)`: how many bases to drop at the start and
/// at the end of every (non-symbolic, non-`*`) allele; `None` if nothing is trimmed.
pub fn trim_amounts(alleles: &[String], trim_forward: bool, trim_reverse: bool) -> Option<(usize, usize)> {
    let special = |a: &str| m2_filter::vcf::is_symbolic(a) || a == "*";
    if alleles.len() <= 1 || alleles.iter().any(|a| a.len() == 1 && a != "*") {
        return None;
    }
    let seqs: Vec<&[u8]> = alleles.iter().filter(|a| !special(a)).map(|a| a.as_bytes()).collect();
    if seqs.is_empty() {
        return None;
    }
    let mut bounds: Vec<(usize, usize)> = seqs.iter().map(|s| (0, s.len())).collect();
    let (mut start_shift, mut end_shift) = (0i64, 0i64);
    let mut min_size = seqs.iter().map(|s| s.len()).min().unwrap();
    let last_same = |b: &[(usize, usize)]| b.iter().zip(&seqs).all(|(r, s)| r.1 >= 1 && s[r.1 - 1] == seqs[0][b[0].1 - 1]);
    let first_same = |b: &[(usize, usize)]| b.iter().zip(&seqs).all(|(r, s)| s[r.0] == seqs[0][b[0].0]);
    while min_size > 0 && last_same(&bounds) {
        bounds.iter_mut().for_each(|b| b.1 -= 1);
        min_size -= 1;
        end_shift += 1;
    }
    while min_size > 0 && first_same(&bounds) {
        bounds.iter_mut().for_each(|b| b.0 += 1);
        min_size -= 1;
        start_shift -= 1;
    }
    // normalizeAlleles with maxShift 0: after trimming from the left the alleles may slide back to the left
    while start_shift < 0 && bounds.iter().all(|b| b.0 >= 1 && b.1 >= 1) && bounds.iter().zip(&seqs).all(|(r, s)| s[r.0 - 1] == seqs[0][bounds[0].0 - 1]) && last_same(&bounds) {
        bounds.iter_mut().for_each(|b| {
            b.0 -= 1;
            b.1 -= 1;
        });
        start_shift += 1;
        end_shift += 1;
    }
    let (end_trim, start_trim) = (end_shift, -start_shift);
    let empty = bounds.iter().any(|b| b.1 == b.0);
    let end_clip = if empty && start_trim == 0 { end_trim - 1 } else { end_trim };
    let start_clip = if empty && start_trim > 0 { start_trim - 1 } else { start_trim };
    let fwd = if trim_forward { start_clip } else { 0 };
    let rev = if trim_reverse { end_clip } else { 0 };
    if fwd == 0 && rev == 0 {
        None
    } else {
        Some((fwd.max(0) as usize, rev.max(0) as usize))
    }
}

/// `AlleleFilterUtils.decodeASFilters`
pub fn decode_as_filters(site: &Site) -> Vec<Vec<String>> {
    let raw = site.attr(AS_FILTER_STATUS_KEY).unwrap_or("").replace(['[', ']'], "");
    if raw.is_empty() {
        return Vec::new();
    }
    raw.split('|').map(|allele| if allele.is_empty() { Vec::new() } else { allele.split(',').map(|s| s.trim().to_string()).collect() }).collect()
}

/// `VariantContextUtils.calculateChromosomeCounts(vc, attributes, true, allSamples)`
pub fn chromosome_counts(site: &mut Site, genos: &[Geno]) {
    chromosome_counts_with(site, genos, true)
}

/// `VariantContextUtils.calculateChromosomeCounts(vc, attributes, removeStaleValues)`
pub fn chromosome_counts_with(site: &mut Site, genos: &[Geno], remove_stale: bool) {
    // `VariantContext.getCalledChrCount`: filtered genotypes do not count
    let called = |g: &&Geno| g.filters.is_none();
    let an: usize = genos.iter().filter(called).map(|g| g.alleles.iter().filter(|a| a.is_some()).count()).sum();
    if an == 0 && remove_stale {
        for k in ["AC", "AF", "AN"] {
            site.remove_attr(k);
        }
        return;
    }
    if genos.is_empty() {
        return;
    }
    site.set_attr("AN", an.to_string());
    if site.alleles.len() > 1 {
        let counts: Vec<usize> = (1..site.alleles.len()).map(|i| genos.iter().filter(called).map(|g| g.alleles.iter().filter(|a| **a == Some(i)).count()).sum()).collect();
        site.set_attr("AC", counts.iter().map(|c| c.to_string()).collect::<Vec<_>>().join(","));
        site.set_attr("AF", counts.iter().map(|c| m2_genotype::javafmt::format_vcf_double(if an == 0 { 0.0 } else { *c as f64 / an as f64 })).collect::<Vec<_>>().join(","));
    } else {
        site.remove_attr("AC");
        site.remove_attr("AF");
    }
}

struct Tool<'a> {
    a: &'a VfArgs,
    /// in the order of `VariantContextUtils.initializeMatchExps` (a `HashMap` keyed by filter name)
    filter_exps: Vec<(String, Expr)>,
    genotype_exps: Vec<(String, Expr)>,
    mask: Option<FeatureSet>,
    /// starts of the SNPs of the input by contig, with their ends, sorted (for `--cluster-window-size`)
    snps: HashMap<String, Vec<(i64, i64)>>,
    samples: &'a [String],
    need_genotypes: bool,
}

/// The expressions in the iteration order of the Java `HashMap<name, expression>` they go through; a repeated name
/// keeps its last expression.
fn match_exps(pairs: &[(String, String)]) -> Res<Vec<(String, Expr)>> {
    let mut unique: Vec<(String, String)> = Vec::new();
    for (n, e) in pairs {
        match unique.iter_mut().find(|(k, _)| k == n) {
            Some(u) => u.1 = e.clone(),
            None => unique.push((n.clone(), e.clone())),
        }
    }
    let hashes: Vec<i32> = unique.iter().map(|(n, _)| m2_likelihood::java_hash::java_string_hash(n)).collect();
    let mut out = Vec::with_capacity(unique.len());
    for i in m2_genotype::ann_stats::java_hashmap_order(&hashes) {
        let (name, text) = &unique[i];
        let expr = vjexl::parse(text).map_err(|e| if e.starts_with("unsupported") { e } else { format!("A USER ERROR has occurred: Argument {name}has a bad value. Invalid expression used ({text}). Please see the JEXL docs for correct syntax.") })?;
        out.push((name.clone(), expr));
    }
    Ok(out)
}

impl Tool<'_> {
    /// Whether the expression matches; `touched` is set when it read the genotypes.
    fn matches(&self, site: &Site, genos: &[Geno], g: Option<usize>, name: &str, e: &Expr, invert: bool, touched: &mut bool) -> Res<bool> {
        let ctx = Ctx { site, samples: self.samples, genotypes: genos, g, touched: Default::default() };
        let m = ctx.matches(e, name, true)?.unwrap_or(self.a.missing_values_evaluate_as_failing);
        *touched |= ctx.touched.get();
        Ok(if invert { !m } else { m })
    }

    fn clustered_snps(&self, site: &Site) -> bool {
        if self.a.cluster_window < 1 || vjexl::variant_type_name(&site.alleles) != "SNP" {
            return false;
        }
        let w = self.a.cluster_window;
        let (qs, qe) = ((site.pos - w).max(1), site.end() + w);
        let Some(all) = self.snps.get(&site.contig) else { return false };
        // sorted by start, then end (IntervalUtils.LEXICOGRAPHICAL_ORDER_COMPARATOR)
        let near: Vec<i64> = all.iter().filter(|s| s.0 <= qe && s.1 >= qs).map(|s| s.0).collect();
        if (near.len() as i64) < self.a.cluster_size {
            return false;
        }
        let n = (self.a.cluster_size - 1) as usize;
        let mut first = 0usize;
        let mut first_pos = near[0];
        while first_pos <= site.pos && first + n < near.len() {
            if near[first + n] - first_pos < w {
                return true;
            }
            first += 1;
            first_pos = near[first];
        }
        false
    }

    /// `VariantFiltration.filter`: the variant with its filters set (and its genotypes, with genotype filters).
    fn filter(&self, variant: &Site, genos: &[Geno]) -> Res<Site> {
        let mut vc = variant.clone();
        if self.a.invalidate_previous_filters {
            vc.filters = None;
        }
        // addMaskIfCoversVariant
        if let Some(mask) = &self.mask {
            let has_mask = vc.filters.as_ref().is_some_and(|f| f.iter().any(|x| *x == self.a.mask_name));
            if !has_mask {
                let ext = self.a.mask_extension;
                let covered = mask.overlapping(&vc.contig, (vc.pos - ext).max(1), vc.end() + ext).next().is_some();
                if covered != self.a.filter_not_in_mask {
                    vc.filters.get_or_insert_with(Vec::new).push(self.a.mask_name.clone());
                }
            }
        }
        let mut out = vc.clone();
        if !self.genotype_exps.is_empty() || self.a.set_filtered_genotype_to_no_call {
            // GATKVariantContextUtils.setFilteredGenotypeToNocall
            let mut new_genos = Vec::with_capacity(genos.len());
            let mut have_no_calls = false;
            for (i, g) in genos.iter().enumerate() {
                if !g.is_called() {
                    new_genos.push(g.clone());
                    continue;
                }
                let mut names: Vec<String> = g.filters.as_ref().map(|f| f.split(';').map(str::to_string).collect()).unwrap_or_default();
                for (name, e) in &self.genotype_exps {
                    if self.matches(&vc, genos, Some(i), name, e, self.a.invert_genotype_filter_expression, &mut false)? {
                        names.push(name.clone());
                    }
                }
                let mut ng = g.clone();
                // GenotypeBuilder.filters(List): sorted
                names.sort_by(|a, b| vcfrt::java_cmp(a, b));
                ng.filters = if names.is_empty() { None } else { Some(names.join(";")) };
                if !names.is_empty() && self.a.set_filtered_genotype_to_no_call {
                    have_no_calls = true;
                    ng.alleles = vec![None; g.alleles.len()];
                }
                new_genos.push(ng);
            }
            if have_no_calls {
                chromosome_counts(&mut out, &new_genos);
            }
            out.genotypes = Genos::Decoded(new_genos);
        }
        let mut filters: Vec<String> = vc.filters.clone().unwrap_or_default();
        let add = |f: &str, filters: &mut Vec<String>| {
            if !filters.iter().any(|x| x == f) {
                filters.push(f.to_string());
            }
        };
        if self.clustered_snps(&vc) {
            add(CLUSTERED_SNP_FILTER_NAME, &mut filters);
        }
        let mut touched = false;
        for (name, e) in &self.filter_exps {
            if self.matches(&vc, genos, None, name, e, self.a.invert_filter_expression, &mut touched)? {
                add(name, &mut filters);
            }
        }
        // an expression that read the genotypes made htsjdk decode them: they are written re-encoded
        if touched && matches!(out.genotypes, Genos::Raw(_)) {
            out.genotypes = Genos::Decoded(genos.to_vec());
        }
        out.filters = if filters.is_empty() {
            if self.a.invalidate_previous_filters { None } else { Some(Vec::new()) }
        } else {
            Some(filters)
        };
        Ok(out)
    }

    /// `apply` with `--apply-allele-specific-filters`: every alternate allele is filtered as its own trimmed
    /// variant (without INFO, filters or genotypes), then `AlleleFilterUtils.addAlleleAndSiteFilters`.
    fn filter_alleles(&self, variant: &Site) -> Res<Site> {
        let mut new_allele_filters: Vec<Vec<String>> = Vec::new();
        for alt in &variant.alleles[1..] {
            let mut split = Site { contig: variant.contig.clone(), pos: variant.pos, id: ".".to_string(), alleles: vec![variant.alleles[0].clone(), alt.clone()], qual: None, filters: None, info: Vec::new(), genotypes: Genos::None };
            if let Some((fwd, rev)) = trim_amounts(&split.alleles, true, true) {
                let special = |a: &str| m2_filter::vcf::is_symbolic(a) || a == "*";
                for a in split.alleles.iter_mut().filter(|a| !special(a)) {
                    *a = a[fwd..a.len() - rev].to_string();
                }
                split.pos += fwd as i64;
            }
            new_allele_filters.push(self.filter(&split, &[])?.filters.unwrap_or_default());
        }
        if new_allele_filters.is_empty() {
            return Ok(variant.clone());
        }
        let mut current = decode_as_filters(variant);
        if !current.is_empty() && new_allele_filters.len() != current.len() {
            return Ok(variant.clone());
        }
        if current.is_empty() || self.a.invalidate_previous_filters {
            current = vec![vec![SITE_LEVEL_FILTERS.to_string()]; new_allele_filters.len()];
        }
        // addAlleleFilters
        let updated: Vec<Vec<String>> = current
            .into_iter()
            .zip(&new_allele_filters)
            .map(|(cur, new)| {
                if new.is_empty() {
                    cur
                } else if cur.is_empty() || (cur.len() == 1 && cur[0] == SITE_LEVEL_FILTERS) {
                    new.clone()
                } else {
                    let mut u = cur;
                    for f in new {
                        if !u.contains(f) {
                            u.push(f.clone());
                        }
                    }
                    u
                }
            })
            .collect();
        let encoded = updated.iter().map(|f| f.join(",")).collect::<Vec<_>>().join("|").replace(['[', ']'], "");
        let mut out = variant.clone();
        out.set_attr(AS_FILTER_STATUS_KEY, encoded);
        if self.a.invalidate_previous_filters {
            out.filters = None;
        }
        // the filters every allele got become site filters
        let common: Vec<&String> = new_allele_filters[0].iter().filter(|f| new_allele_filters[1..].iter().all(|o| o.contains(f))).collect();
        for f in common {
            let fs = out.filters.get_or_insert_with(Vec::new);
            if !fs.contains(f) {
                fs.push(f.clone());
            }
        }
        if out.filters.as_ref().is_none_or(|f| f.is_empty()) && !self.a.invalidate_previous_filters {
            out.filters = Some(Vec::new());
        }
        Ok(out)
    }
}

/// Counts of a run.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct VfSummary {
    pub records: usize,
    pub filtered: usize,
}

/// Runs the tool on the records of `input` that `traversed` selects (the `-L` traversal; SNP clusters look at
/// all records of the input, as GATK's queries of the VCF do).
pub fn run_variant_filtration(input: &VcfFile, traversed: &dyn Fn(usize) -> bool, a: &VfArgs, out_vcf: &Path) -> Res<VfSummary> {
    if a.cluster_size <= 1 {
        return Err("A USER ERROR has occurred: Argument cluster-size has a bad value: values lower than 2 are not allowed".into());
    }
    if a.mask_extension < 0 {
        return Err("A USER ERROR has occurred: Argument mask-extension has a bad value: negative values are not allowed".into());
    }
    if a.filter_not_in_mask && a.mask.is_none() {
        return Err("A USER ERROR has occurred: Argument filter-not-in-mask has a bad value: argument not allowed if mask argument is not provided".into());
    }
    if a.mask_description.is_some() && a.mask.is_none() {
        return Err("A USER ERROR has occurred: Argument mask-description has a bad value: argument not allowed if mask argument is not provided".into());
    }
    let filter_exps = match_exps(&a.filters)?;
    let genotype_exps = match_exps(&a.genotype_filters)?;
    let mask = match &a.mask {
        Some(p) => Some(FeatureSet::read(p)?),
        None => None,
    };
    let mut snps: HashMap<String, Vec<(i64, i64)>> = HashMap::new();
    if a.cluster_window > 0 {
        for r in input.records.iter().filter(|r| r.is_snp()) {
            snps.entry(r.contig.clone()).or_default().push((r.pos, r.pos + r.reference().len() as i64 - 1));
        }
        for v in snps.values_mut() {
            v.sort();
        }
    }
    let need_genotypes = !genotype_exps.is_empty() || a.set_filtered_genotype_to_no_call || filter_exps.iter().any(|(_, e)| e.needs_genotypes());
    let tool = Tool { a, filter_exps, genotype_exps, mask, snps, samples: &input.header.samples, need_genotypes };

    // header: the input lines, then the lines of the tool
    let mut add: Vec<String> = Vec::new();
    if a.apply_allele_specific_filters {
        add.push(AS_FILTER_STATUS_LINE.to_string());
    }
    if a.set_filtered_genotype_to_no_call {
        add.extend(CHROMOSOME_COUNT_LINES.iter().map(|s| s.to_string()));
    }
    if a.cluster_window > 0 {
        add.push(vcfrt::filter_header_line(CLUSTERED_SNP_FILTER_NAME, "SNPs found in clusters"));
    }
    if !tool.genotype_exps.is_empty() {
        add.push(FT_LINE.to_string());
    }
    let describe = |text: &str| if a.invert_filter_expression { format!("Inverse of: {text}") } else { text.to_string() };
    let text_of = |pairs: &[(String, String)], name: &str| pairs.iter().rev().find(|(n, _)| n == name).map(|(_, e)| e.trim().to_string()).unwrap_or_default();
    for (name, _) in &tool.filter_exps {
        add.push(vcfrt::filter_header_line(name, &describe(&text_of(&a.filters, name))));
    }
    for (name, _) in &tool.genotype_exps {
        add.push(vcfrt::filter_header_line(name, &describe(&text_of(&a.genotype_filters, name))));
    }
    if tool.mask.is_some() {
        let d = match &a.mask_description {
            Some(d) => d.as_str(),
            None if a.filter_not_in_mask => "Doesn't overlap a user-input mask",
            None => "Overlaps a user-input mask",
        };
        add.push(vcfrt::filter_header_line(&a.mask_name, d));
    }
    add.extend(a.tool_header_lines.iter().cloned());
    // a line of the tool with the key and ID of an input line takes its place only if it is the same line: the
    // header is a set of lines
    let lines = merged_sorted_header(&input.header.meta_lines, &[], &add);
    let mut out_header = VcfHeader { meta_lines: lines.clone(), ..Default::default() };
    for l in &lines {
        out_header.parse_info_line(l);
    }
    let mut w = crate::vcf_index::create_vcf(out_vcf, false).map_err(|e| format!("{}: {e}", out_vcf.display()))?;
    for l in &lines {
        writeln!(w, "{l}")?;
    }
    writeln!(w, "{}", input.header.chrom_line)?;

    let mut summary = VfSummary::default();
    let n_samples = input.header.samples.len();
    for (i, r) in input.records.iter().enumerate() {
        if !traversed(i) {
            continue;
        }
        let site = Site::from_record(r, &input.header.samples)?;
        let out = if a.apply_allele_specific_filters {
            tool.filter_alleles(&site)?
        } else {
            let genos = if tool.need_genotypes { site.genotypes_view(n_samples)? } else { Vec::new() };
            tool.filter(&site, &genos)?
        };
        summary.records += 1;
        summary.filtered += out.is_filtered() as usize;
        writeln!(w, "{}", out.to_line(&out_header.info)?)?;
    }
    w.flush()?;
    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn trimming() {
        let v = |a: &[&str]| a.iter().map(|s| s.to_string()).collect::<Vec<_>>();
        assert_eq!(trim_amounts(&v(&["A", "G"]), true, true), None);
        assert_eq!(trim_amounts(&v(&["CA", "C"]), true, true), None);
        assert_eq!(trim_amounts(&v(&["GCA", "GC"]), true, true), Some((1, 0)));
        assert_eq!(trim_amounts(&v(&["ACGT", "AGGT"]), true, true), Some((1, 2)));
        assert_eq!(trim_amounts(&v(&["CAA", "CA"]), true, true), Some((0, 1)));
        assert_eq!(trim_amounts(&v(&["ACGT", "AGGT"]), false, true), Some((0, 2)));
    }
}

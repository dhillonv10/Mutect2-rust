//! `SelectVariants` (GATK 4.6.1.0): a subset of the records of a VCF (JEXL expressions, types, IDs, filters, allele
//! counts, indel sizes) and of its samples, with AC / AN / AF / DP recomputed for the samples kept.

use crate::left_align::reference_header_lines;
use crate::merge_vcfs::JavaPriorityQueue;
use crate::variant_filtration::{chromosome_counts_with, trim_amounts, CHROMOSOME_COUNT_LINES};
use crate::vcfrt::{java_cmp, Geno, Genos, Site};
use crate::vjexl::{self, genotype_type_name, Ctx, Expr};
use crate::Res;
use m2_active::reference::Reference;
use m2_filter::vcf::{is_symbolic, merged_sorted_header, VcfFile, VcfHeader};
use std::collections::HashSet;
use std::io::Write;
use std::path::Path;

const DP_LINE: &str = "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth; some reads may have been filtered\">";
const ORIGINAL_LINES: [&str; 3] = [
    "##INFO=<ID=AC_Orig,Number=A,Type=Integer,Description=\"Original AC\">",
    "##INFO=<ID=AF_Orig,Number=A,Type=Float,Description=\"Original AF\">",
    "##INFO=<ID=AN_Orig,Number=1,Type=Integer,Description=\"Original AN\">",
];
const ORIGINAL_DP_LINE: &str = "##INFO=<ID=DP_Orig,Number=1,Type=Integer,Description=\"Original DP\">";
pub const VARIANT_TYPES: [&str; 6] = ["NO_VARIATION", "SNP", "MNP", "INDEL", "SYMBOLIC", "MIXED"];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AlleleRestriction {
    All,
    Biallelic,
    Multiallelic,
}

#[derive(Clone, Debug)]
pub struct SvArgs {
    pub sample_names: Vec<String>,
    pub sample_expressions: Vec<String>,
    pub exclude_sample_names: Vec<String>,
    pub exclude_sample_expressions: Vec<String>,
    pub select: Vec<String>,
    pub select_genotype: Vec<String>,
    pub apply_jexl_first: bool,
    pub invert_select: bool,
    pub exclude_non_variants: bool,
    pub exclude_filtered: bool,
    pub preserve_alleles: bool,
    pub remove_unused_alternates: bool,
    pub restrict_alleles_to: AlleleRestriction,
    pub keep_original_ac: bool,
    pub keep_original_dp: bool,
    pub fraction_to_keep: f64,
    pub types_to_include: Vec<String>,
    pub types_to_exclude: Vec<String>,
    pub ignore_non_ref_in_types: bool,
    pub keep_ids: Vec<String>,
    pub exclude_ids: Vec<String>,
    pub max_indel_size: i64,
    pub min_indel_size: i64,
    pub max_filtered_genotypes: i64,
    pub min_filtered_genotypes: i64,
    pub max_fraction_filtered_genotypes: f64,
    pub min_fraction_filtered_genotypes: f64,
    pub max_nocall_number: i64,
    pub max_nocall_fraction: f64,
    pub set_filtered_gt_to_nocall: bool,
    pub drop_info_annotations: Vec<String>,
    pub drop_genotype_annotations: Vec<String>,
    pub allow_nonoverlapping_samples: bool,
    pub suppress_reference_path: bool,
    pub fail_on_unsorted_genotype: bool,
    pub tool_header_lines: Vec<String>,
}

impl Default for SvArgs {
    fn default() -> Self {
        SvArgs {
            sample_names: Vec::new(),
            sample_expressions: Vec::new(),
            exclude_sample_names: Vec::new(),
            exclude_sample_expressions: Vec::new(),
            select: Vec::new(),
            select_genotype: Vec::new(),
            apply_jexl_first: false,
            invert_select: false,
            exclude_non_variants: false,
            exclude_filtered: false,
            preserve_alleles: false,
            remove_unused_alternates: false,
            restrict_alleles_to: AlleleRestriction::All,
            keep_original_ac: false,
            keep_original_dp: false,
            fraction_to_keep: 1.0,
            types_to_include: Vec::new(),
            types_to_exclude: Vec::new(),
            ignore_non_ref_in_types: false,
            keep_ids: Vec::new(),
            exclude_ids: Vec::new(),
            max_indel_size: i32::MAX as i64,
            min_indel_size: 0,
            max_filtered_genotypes: i32::MAX as i64,
            min_filtered_genotypes: 0,
            max_fraction_filtered_genotypes: 1.0,
            min_fraction_filtered_genotypes: 0.0,
            max_nocall_number: i32::MAX as i64,
            max_nocall_fraction: 1.0,
            set_filtered_gt_to_nocall: false,
            drop_info_annotations: Vec::new(),
            drop_genotype_annotations: Vec::new(),
            allow_nonoverlapping_samples: false,
            suppress_reference_path: false,
            fail_on_unsorted_genotype: false,
            tool_header_lines: Vec::new(),
        }
    }
}

/// `VariantContext.getType(ignoreNonRef)` as its enum name.
pub fn variant_type(alleles: &[String], ignore_non_ref: bool) -> &'static str {
    if alleles.len() <= 1 {
        return "NO_VARIATION";
    }
    let r = &alleles[0];
    let mut t: Option<&'static str> = None;
    let mut non_ref_found = false;
    for a in &alleles[1..] {
        if ignore_non_ref && (a == "<NON_REF>" || a == "<*>") {
            non_ref_found = true;
            continue;
        }
        let bt = if is_symbolic(a) {
            "SYMBOLIC"
        } else if a.len() == r.len() {
            if a.len() == 1 { "SNP" } else { "MNP" }
        } else {
            "INDEL"
        };
        match t {
            None => t = Some(bt),
            Some(prev) if prev != bt => return "MIXED",
            _ => {}
        }
    }
    match t {
        Some(t) => t,
        None if non_ref_found => "NO_VARIATION",
        None => "NO_VARIATION",
    }
}

/// How `AlleleSubsettingUtils.subsetAlleles` sets the GT of a genotype.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Assign {
    /// `DO_NOT_ASSIGN_GENOTYPES`: the alleles of the genotype stay (all of them are kept)
    Keep,
}

/// `AlleleSubsettingUtils.subsetAlleles(genotypes, 0, originalAlleles, allelesToKeep, null, DO_NOT_ASSIGN_GENOTYPES)`:
/// `kept[i]` is the index among the original alleles of the new allele `i` (`kept[0] == 0`).
pub fn subset_alleles(genos: &[Geno], n_original: usize, kept: &[usize], at: &str) -> Res<Vec<Geno>> {
    let mut index_of: Vec<Option<usize>> = vec![None; n_original];
    for (new, &old) in kept.iter().enumerate() {
        index_of[old] = Some(new);
    }
    let mut out = Vec::with_capacity(genos.len());
    for g in genos {
        let ploidy = g.alleles.len();
        let mut new_pl: Option<Vec<f64>> = None;
        let mut new_log10_gq = f64::NEG_INFINITY;
        if let Some(pl) = &g.pl {
            let n = n_original;
            let (expected, picked): (usize, Vec<usize>) = match ploidy {
                0 => (1, vec![0]),
                1 => (n, kept.to_vec()),
                2 => (n * (n + 1) / 2, (0..kept.len()).flat_map(|k| (0..=k).map(move |j| (j, k))).map(|(j, k)| kept[k] * (kept[k] + 1) / 2 + kept[j]).collect()),
                p => return Err(format!("subsetting the alleles of a genotype with PL and ploidy {p} is not ported ({at})").into()),
            };
            if pl.len() == expected {
                let mut l: Vec<f64> = picked.iter().map(|&i| pl[i] as f64 / -10.0).collect();
                let max = l.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                if max != 0.0 {
                    l.iter_mut().for_each(|x| *x -= max);
                }
                if l.len() > 1 {
                    let best = l.iter().enumerate().fold(0, |b, (i, x)| if *x > l[b] { i } else { b });
                    let others = l.iter().enumerate().filter(|(i, _)| *i != best).map(|(_, x)| *x).fold(f64::NEG_INFINITY, f64::max);
                    new_log10_gq = -(l[best] - others);
                } else {
                    new_log10_gq = g.gq.unwrap_or(-1) as f64 / -10.0;
                }
                new_pl = Some(l);
            }
        } else if let Some(gq) = g.gq {
            new_log10_gq = -0.1 * gq as f64;
        }
        let mut ng = g.clone();
        ng.attrs.retain(|(k, _)| !matches!(k.as_str(), "PP" | "GP" | "PG"));
        if ng.attrs.iter().any(|(k, _)| k == "SAC") {
            return Err(format!("subsetting the alleles of a genotype with the SAC annotation is not ported ({at})").into());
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
        // makeGenotypeCall(DO_NOT_ASSIGN_GENOTYPES)
        let kind = genotype_type_name(g);
        let mut done = false;
        ng.alleles = g.alleles.iter().map(|a| a.and_then(|x| index_of[x])).collect();
        if (kind == "HOM_REF" || kind == "NO_CALL") && g.gq == Some(0) {
            ng.alleles = vec![None; ploidy];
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
            if let (Some(ad), true) = (&g.ad, ng.ad.is_some()) {
                if kept.iter().any(|&k| k >= ad.len()) {
                    return Err(format!("java.lang.ArrayIndexOutOfBoundsException: AD has fewer values than alleles at {at}").into());
                }
                ng.ad = Some(kept.iter().map(|&k| ad[k]).collect());
            }
        }
        out.push(ng);
    }
    Ok(out)
}

/// SelectVariants turns an `IllegalArgumentException` of the evaluation into a user error (its JEXL engine is not
/// silent: an expression that fails, e.g. on a list value, stops the tool).
fn jexl_error(m: String) -> String {
    const SEE: &str = "See https://gatk.broadinstitute.org/hc/en-us/articles/360035891011-JEXL-filtering-expressions for documentation on using JEXL in GATK";
    if let Some(rest) = m.strip_prefix("java.lang.IllegalArgumentException: ") {
        let rest = match rest.find(" (") {
            Some(i) if rest.starts_with("Invalid JEXL expression detected for ") => &rest[..i],
            _ => rest,
        };
        format!("A USER ERROR has occurred: {rest}\n{SEE}")
    } else if let Some(rest) = m.strip_prefix("java.lang.NumberFormatException: ") {
        format!("A USER ERROR has occurred: {rest}\n{SEE}")
    } else {
        m
    }
}

/// A record on its way through the tool: the site, and its decoded genotypes with their sample names.
struct Rec {
    site: Site,
    names: std::rc::Rc<Vec<String>>,
    genos: Vec<Geno>,
    /// htsjdk decoded the genotypes (they are written re-encoded)
    decoded: bool,
}

impl Rec {
    fn touch(&mut self) {
        self.decoded = true;
    }
}

struct Tool<'a> {
    a: &'a SvArgs,
    /// the samples kept, sorted
    samples: Vec<String>,
    sample_set: HashSet<String>,
    no_samples_specified: bool,
    info_jexls: Vec<(String, Expr)>,
    genotype_jexls: Vec<(String, Expr)>,
}

impl Tool<'_> {
    fn passes_jexl(&self, rec: &mut Rec) -> Res<bool> {
        if self.info_jexls.is_empty() && self.genotype_jexls.is_empty() {
            return Ok(true);
        }
        let invert = |b: bool| if self.a.invert_select { !b } else { b };
        let mut touched = false;
        let mut result = false;
        for (name, e) in &self.info_jexls {
            let ctx = Ctx { site: &rec.site, samples: &rec.names, genotypes: &rec.genos, g: None, touched: Default::default() };
            let m = ctx.matches(e, name, false).map_err(jexl_error)?.unwrap_or(false);
            touched |= ctx.touched.get();
            if invert(m) {
                result = true;
                break;
            }
        }
        if !result {
            'outer: for (name, e) in &self.genotype_jexls {
                touched = true;
                for i in 0..rec.genos.len() {
                    let ctx = Ctx { site: &rec.site, samples: &rec.names, genotypes: &rec.genos, g: Some(i), touched: Default::default() };
                    if invert(ctx.matches(e, name, false).map_err(jexl_error)?.unwrap_or(false)) {
                        result = true;
                        break 'outer;
                    }
                }
            }
        }
        if touched {
            rec.touch();
        }
        Ok(result)
    }

    /// `subsetGenotypesBySampleNames`
    fn subset(&self, mut rec: Rec) -> Res<Rec> {
        if self.no_samples_specified && !self.a.remove_unused_alternates {
            return Ok(rec);
        }
        if rec.names.is_empty() && !self.a.remove_unused_alternates {
            return Ok(rec);
        }
        if !rec.names.is_empty() {
            rec.touch();
        }
        let at = format!("{}:{}", rec.site.contig, rec.site.pos);
        // VariantContext.subContextFromSamples(samples, removeUnusedAlternates)
        let all_kept = rec.names.iter().all(|n| self.sample_set.contains(n));
        if all_kept && !self.a.remove_unused_alternates {
            return Ok(rec);
        }
        // the samples kept, in the order of the output header
        let picked: Vec<usize> = self.samples.iter().filter_map(|s| rec.names.iter().position(|n| n == s)).collect();
        let sub_genos: Vec<Geno> = picked.iter().map(|&i| rec.genos[i].clone()).collect();
        let sub_names: Vec<String> = picked.iter().map(|&i| rec.names[i].clone()).collect();
        let n_alleles = rec.site.alleles.len();
        let kept: Vec<usize> = if self.a.remove_unused_alternates {
            let mut used = vec![false; n_alleles];
            let mut added_ref = false;
            for g in &sub_genos {
                for a in g.alleles.iter().flatten() {
                    used[*a] = true;
                    added_ref |= *a == 0;
                }
            }
            if !added_ref {
                used[0] = true;
            }
            (0..n_alleles).filter(|&i| used[i]).collect()
        } else {
            (0..n_alleles).collect()
        };
        if sub_genos.len() == rec.genos.len() && kept.len() == n_alleles {
            return Ok(rec);
        }
        let new_genos = if kept.len() != n_alleles { subset_alleles(&sub_genos, n_alleles, &kept, &at)? } else { sub_genos };
        let original = rec.site.clone();
        let mut site = rec.site;
        site.alleles = kept.iter().map(|&i| original.alleles[i].clone()).collect();
        site.remove_attr("MLEAC");
        site.remove_attr("MLEAF");
        // addAnnotations
        if self.a.keep_original_ac {
            let reorder = |key: &str| -> Res<Option<String>> {
                let Some((_, v)) = original.info.iter().find(|(k, _)| k == key) else { return Ok(None) };
                let value = v.clone().unwrap_or_else(|| "true".to_string());
                if kept.len() == n_alleles {
                    return Ok(Some(value));
                }
                let tokens: Vec<&str> = value.split(',').collect();
                let mut out = Vec::new();
                for &k in &kept[1..] {
                    out.push(*tokens.get(k - 1).ok_or_else(|| format!("java.lang.IllegalArgumentException: the old attribute has an incorrect number of elements: {value} (at {at})"))?);
                }
                // an empty list is written as "."
                Ok(Some(if out.is_empty() { ".".to_string() } else { out.join(",") }))
            };
            if let Some(v) = reorder("AC")? {
                site.set_attr("AC_Orig", v);
            }
            if let Some(v) = reorder("AF")? {
                site.set_attr("AF_Orig", v);
            }
            if let Some((_, v)) = original.info.iter().find(|(k, _)| k == "AN") {
                site.info.retain(|(k, _)| k != "AN_Orig");
                site.info.push(("AN_Orig".to_string(), v.clone()));
            }
        }
        chromosome_counts_with(&mut site, &new_genos, false);
        if self.a.keep_original_dp {
            if let Some((_, v)) = original.info.iter().find(|(k, _)| k == "DP") {
                site.info.retain(|(k, _)| k != "DP_Orig");
                site.info.push(("DP_Orig".to_string(), v.clone()));
            }
        }
        let mut saw_dp = false;
        let mut depth: i64 = 0;
        for &i in &picked {
            let g = &rec.genos[i];
            if g.filters.is_none() {
                if let Some(dp) = g.dp {
                    depth += dp as i64;
                    saw_dp = true;
                }
            }
        }
        if saw_dp {
            site.set_attr("DP", (depth as i32).to_string());
        }
        if !self.a.preserve_alleles {
            if let Some((fwd, rev)) = trim_amounts(&site.alleles, true, true) {
                let special = |a: &str| is_symbolic(a) || a == "*";
                for a in site.alleles.iter_mut().filter(|a| !special(a)) {
                    *a = a[fwd..a.len() - rev].to_string();
                }
                site.pos += fwd as i64;
            }
        }
        Ok(Rec { site, names: std::rc::Rc::new(sub_names), genos: new_genos, decoded: true })
    }
}

#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct SvSummary {
    pub records_in: usize,
    pub records_out: usize,
}

/// The expressions in the order of the Java `HashMap<name, expression>` they go through.
fn match_exps(prefix: &str, exprs: &[String]) -> Res<Vec<(String, Expr)>> {
    let names: Vec<String> = (0..exprs.len()).map(|i| format!("{prefix}-{i}")).collect();
    let hashes: Vec<i32> = names.iter().map(|n| m2_likelihood::java_hash::java_string_hash(n)).collect();
    let mut out = Vec::new();
    for i in m2_genotype::ann_stats::java_hashmap_order(&hashes) {
        let expr = vjexl::parse(&exprs[i]).map_err(|e| if e.starts_with("unsupported") { e } else { format!("A USER ERROR has occurred: Argument {}has a bad value. Invalid expression used ({}). Please see the JEXL docs for correct syntax.", names[i], exprs[i]) })?;
        out.push((names[i].clone(), expr));
    }
    Ok(out)
}

/// Runs the tool on the records of `input` that `traversed` selects.
pub fn run_select_variants(input: &VcfFile, traversed: &dyn Fn(usize) -> bool, reference: Option<&Reference>, a: &SvArgs, out_vcf: &Path) -> Res<SvSummary> {
    let input_samples = &input.header.samples;
    let sorted_input = input_samples.windows(2).all(|w| java_cmp(&w[0], &w[1]) != std::cmp::Ordering::Greater);
    if !sorted_input && a.fail_on_unsorted_genotype {
        return Err("A USER ERROR has occurred: Input file genotypes are unsorted and we are in strict genotype ordering validation mode.".into());
    }
    for t in a.types_to_include.iter().chain(&a.types_to_exclude) {
        if !VARIANT_TYPES.contains(&t.as_str()) {
            return Err(format!("A USER ERROR has occurred: Argument select-type-to-include has a bad value: {t} (one of {})", VARIANT_TYPES.join(", ")).into());
        }
    }
    let info_jexls = match_exps("select", &a.select)?;
    let genotype_jexls = match_exps("genotype-select", &a.select_genotype)?;

    // createSampleNameInclusionList
    let mut vcf_samples: Vec<String> = input_samples.clone();
    vcf_samples.sort_by(|x, y| java_cmp(x, y));
    let by_expressions = |expressions: &[String]| -> Res<Vec<String>> {
        let patterns: Vec<regex::Regex> = expressions.iter().map(|e| regex::Regex::new(e).map_err(|x| format!("bad sample expression '{e}': {x}"))).collect::<Result<_, _>>()?;
        Ok(vcf_samples.iter().filter(|s| expressions.contains(s) || patterns.iter().any(|p| p.is_match(s))).cloned().collect())
    };
    let from_expressions = by_expressions(&a.sample_expressions)?;
    let mut not_in_header: Vec<String> = Vec::new();
    for s in &a.sample_names {
        if !vcf_samples.contains(s) && !not_in_header.contains(s) {
            not_in_header.push(s.clone());
        }
    }
    let mut samples: Vec<String> = a.sample_names.clone();
    samples.extend(from_expressions);
    if !not_in_header.is_empty() {
        if a.allow_nonoverlapping_samples {
            samples.retain(|s| !not_in_header.contains(s));
        } else {
            return Err(format!(
                "A USER ERROR has occurred: Bad input: Samples entered on command line (through -sf or -sn) that are not present in the VCF.\n\nA list of these samples:\n\n{}\n\nTo ignore these samples, run with --allow-nonoverlapping-command-line-samples",
                not_in_header.join(",")
            )
            .into());
        }
    }
    let mut no_samples_specified = false;
    if samples.is_empty() {
        samples = vcf_samples.clone();
        no_samples_specified = true;
    }
    let xl_from_expressions = by_expressions(&a.exclude_sample_expressions)?;
    samples.retain(|s| !a.exclude_sample_names.contains(s) && !xl_from_expressions.contains(s));
    no_samples_specified = no_samples_specified && a.exclude_sample_names.is_empty() && xl_from_expressions.is_empty();
    samples.sort_by(|x, y| java_cmp(x, y));
    samples.dedup();
    if samples.is_empty() && !no_samples_specified {
        return Err("A USER ERROR has occurred: All samples requested to be included were also requested to be excluded.".into());
    }
    let mut selected_types: Vec<&str> = if a.types_to_include.is_empty() { VARIANT_TYPES.to_vec() } else { a.types_to_include.iter().map(String::as_str).collect() };
    selected_types.retain(|t| !a.types_to_exclude.iter().any(|x| x == t));

    // header
    let merged = crate::merge_vcfs::smart_merge_headers(std::slice::from_ref(&input.header.meta_lines))?;
    let is_line = |l: &str, kind: &str, id: &str| l.strip_prefix(&format!("##{kind}=<ID={id}")).is_some_and(|r| r.starts_with(',') || r.starts_with('>'));
    let mut lines: Vec<String> = merged
        .into_iter()
        .filter(|l| !["AC", "AF", "AN", "DP"].iter().any(|k| is_line(l, "INFO", k)))
        .filter(|l| !a.drop_info_annotations.iter().any(|k| is_line(l, "INFO", k)) && !a.drop_genotype_annotations.iter().any(|k| is_line(l, "FORMAT", k)))
        .collect();
    let mut add: Vec<String> = a.tool_header_lines.clone();
    if a.keep_original_ac {
        add.extend(ORIGINAL_LINES.iter().map(|s| s.to_string()));
    }
    if a.keep_original_dp {
        add.push(ORIGINAL_DP_LINE.to_string());
    }
    add.extend(CHROMOSOME_COUNT_LINES.iter().map(|s| s.to_string()));
    add.push(DP_LINE.to_string());
    add.retain(|l| !a.drop_info_annotations.iter().any(|k| is_line(l, "INFO", k)));
    match reference {
        Some(r) => {
            lines.retain(|l| !l.starts_with("##contig=") && !l.starts_with("##reference="));
            add.extend(reference_header_lines(r, a.suppress_reference_path));
        }
        None => {
            let dict = crate::vcfrt::contig_dictionary(&input.header.meta_lines);
            if !dict.is_empty() {
                lines.retain(|l| !l.starts_with("##contig=") && !l.starts_with("##reference="));
                for (name, len) in dict {
                    let len = len.ok_or_else(|| format!("htsjdk.tribble.TribbleException: Contig {name} does not have a length field."))?;
                    add.push(format!("##contig=<ID={name},length={len}>"));
                }
            }
        }
    }
    let lines = merged_sorted_header(&lines, &[], &add);
    let mut out_header = VcfHeader { meta_lines: lines.clone(), ..Default::default() };
    for l in &lines {
        out_header.parse_info_line(l);
    }
    let chrom_line = crate::vcfrt::chrom_line_with(&input.header.chrom_line, &samples.iter().collect::<Vec<_>>());
    let mut w = crate::vcf_index::create_vcf(out_vcf, false).map_err(|e| format!("{}: {e}", out_vcf.display()))?;
    for l in &lines {
        writeln!(w, "{l}")?;
    }
    writeln!(w, "{chrom_line}")?;

    let tool = Tool { a, sample_set: samples.iter().cloned().collect(), samples, no_samples_specified, info_jexls, genotype_jexls };
    let need_genotypes_always = !(tool.no_samples_specified && !a.remove_unused_alternates)
        || a.set_filtered_gt_to_nocall
        || a.exclude_non_variants
        || !tool.genotype_jexls.is_empty()
        || tool.info_jexls.iter().any(|(_, e)| e.needs_genotypes())
        || !a.drop_genotype_annotations.is_empty()
        || a.max_filtered_genotypes != i32::MAX as i64
        || a.min_filtered_genotypes != 0
        || a.max_fraction_filtered_genotypes != 1.0
        || a.min_fraction_filtered_genotypes != 0.0
        || a.max_nocall_number != i32::MAX as i64
        || a.max_nocall_fraction != 1.0;
    let input_names = std::rc::Rc::new(input_samples.clone());
    let keep_ids: HashSet<&str> = a.keep_ids.iter().map(String::as_str).collect();
    let exclude_ids: HashSet<&str> = a.exclude_ids.iter().map(String::as_str).collect();
    let mut random = m2_math::random::JavaRandom::gatk();
    let mut summary = SvSummary::default();
    // pendingVariants: records wait until no record that starts before them can come (trimming moves starts)
    let by_start = |x: &Rec, y: &Rec| x.site.pos.cmp(&y.site.pos);
    let mut pending: JavaPriorityQueue<Rec> = JavaPriorityQueue::new();
    let header_samples = &tool.samples;
    let emit = |rec: Rec, w: &mut dyn Write, summary: &mut SvSummary| -> Res<()> {
        let mut site = rec.site;
        if rec.decoded && !header_samples.is_empty() {
            let genos: Vec<Geno> = header_samples.iter().map(|s| rec.names.iter().position(|n| n == s).map(|i| rec.genos[i].clone())).collect::<Option<Vec<_>>>().ok_or("a selected sample is missing from a record")?;
            site.genotypes = Genos::Decoded(genos);
        } else if header_samples.is_empty() {
            site.genotypes = Genos::None;
        }
        writeln!(w, "{}", site.to_line(&out_header.info)?)?;
        summary.records_out += 1;
        Ok(())
    };
    for (i, r) in input.records.iter().enumerate() {
        if !traversed(i) {
            continue;
        }
        // makeVariantFilter: types and IDs
        if !selected_types.contains(&variant_type(&r.alleles, a.ignore_non_ref_in_types)) {
            continue;
        }
        if !keep_ids.is_empty() && !keep_ids.contains(r.cols[2].as_str()) {
            continue;
        }
        if !exclude_ids.is_empty() && exclude_ids.contains(r.cols[2].as_str()) {
            continue;
        }
        summary.records_in += 1;
        while let Some(head) = pending.peek() {
            if head.site.pos <= r.pos || head.site.contig != r.contig {
                let rec = pending.poll(&by_start).unwrap();
                emit(rec, &mut w, &mut summary)?;
            } else {
                break;
            }
        }
        let site = Site::from_record(r, input_samples)?;
        let decoded = matches!(site.genotypes, Genos::Decoded(_));
        let genos = if need_genotypes_always || decoded { site.genotypes_view(input_samples.len())? } else { Vec::new() };
        let mut rec = Rec { site, names: input_names.clone(), genos, decoded };

        // applyFirstRoundOfFiltering
        if a.exclude_filtered && rec.site.is_filtered() {
            continue;
        }
        if a.fraction_to_keep < 1.0 && random.next_double() >= a.fraction_to_keep {
            continue;
        }
        let n_alleles = rec.site.alleles.len();
        if a.restrict_alleles_to == AlleleRestriction::Biallelic && n_alleles != 2 {
            continue;
        }
        if a.restrict_alleles_to == AlleleRestriction::Multiallelic && n_alleles == 2 {
            continue;
        }
        let kind = variant_type(&rec.site.alleles, false);
        if kind == "INDEL" || kind == "MIXED" {
            let len = |x: &str| if is_symbolic(x) { 0 } else { x.len() as i64 };
            let reference_len = len(&rec.site.alleles[0]);
            if rec.site.alleles[1..].iter().any(|x| (len(x) - reference_len).abs() > a.max_indel_size || (len(x) - reference_len).abs() < a.min_indel_size) {
                continue;
            }
        }
        if a.apply_jexl_first && !tool.passes_jexl(&mut rec)? {
            continue;
        }
        let selected = |rec: &Rec| -> Vec<usize> { rec.names.iter().enumerate().filter(|(_, n)| tool.sample_set.contains(*n)).map(|(i, _)| i).collect() };
        if a.max_filtered_genotypes != i32::MAX as i64 || a.min_filtered_genotypes != 0 || a.max_fraction_filtered_genotypes != 1.0 || a.min_fraction_filtered_genotypes != 0.0 {
            rec.touch();
            let n = selected(&rec).into_iter().filter(|&i| rec.genos[i].filters.as_ref().is_some_and(|f| !f.is_empty())).count() as i64;
            // an integer division in GATK
            let fraction = if tool.samples.is_empty() { 0.0 } else { (n / tool.samples.len() as i64) as f64 };
            if n > a.max_filtered_genotypes || n < a.min_filtered_genotypes || fraction > a.max_fraction_filtered_genotypes || fraction < a.min_fraction_filtered_genotypes {
                continue;
            }
        }
        if a.max_nocall_number != i32::MAX as i64 || a.max_nocall_fraction != 1.0 {
            rec.touch();
            let n = selected(&rec).into_iter().filter(|&i| genotype_type_name(&rec.genos[i]) == "NO_CALL").count() as i64;
            let fraction = if tool.samples.is_empty() { 0.0 } else { n as f64 / tool.samples.len() as f64 };
            if n > a.max_nocall_number || fraction > a.max_nocall_fraction {
                continue;
            }
        }
        let mut rec = tool.subset(rec)?;
        if a.set_filtered_gt_to_nocall {
            rec.touch();
            let mut have_no_calls = false;
            for g in rec.genos.iter_mut() {
                if g.is_called() && g.filters.is_some() {
                    g.alleles = vec![None; g.alleles.len()];
                    have_no_calls = true;
                }
            }
            if have_no_calls {
                chromosome_counts_with(&mut rec.site, &rec.genos, true);
            }
        }
        if a.exclude_non_variants {
            let variant = rec.site.alleles.len() > 1;
            let polymorphic = variant && {
                if rec.names.is_empty() {
                    true
                } else {
                    rec.touch();
                    let called = |g: &&Geno| g.filters.is_none();
                    let all: usize = rec.genos.iter().filter(called).map(|g| g.alleles.iter().flatten().count()).sum();
                    let reference: usize = rec.genos.iter().filter(called).map(|g| g.alleles.iter().flatten().filter(|x| **x == 0).count()).sum();
                    all != reference
                }
            };
            let spanning_deletion_only = rec.site.alleles.len() == 2 && rec.site.alleles[1] == "*";
            if !polymorphic || spanning_deletion_only {
                continue;
            }
        }
        if !a.apply_jexl_first && !tool.passes_jexl(&mut rec)? {
            continue;
        }
        // dropAnnotations
        for k in &a.drop_info_annotations {
            rec.site.remove_attr(k);
        }
        if !a.drop_genotype_annotations.is_empty() {
            rec.touch();
            for g in rec.genos.iter_mut() {
                g.attrs.retain(|(k, _)| !a.drop_genotype_annotations.contains(k));
            }
        }
        pending.offer(rec, &by_start);
    }
    while let Some(rec) = pending.poll(&by_start) {
        emit(rec, &mut w, &mut summary)?;
    }
    w.flush()?;
    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn types() {
        let v = |a: &[&str]| a.iter().map(|s| s.to_string()).collect::<Vec<_>>();
        assert_eq!(variant_type(&v(&["A"]), false), "NO_VARIATION");
        assert_eq!(variant_type(&v(&["A", "T", "<NON_REF>"]), false), "MIXED");
        assert_eq!(variant_type(&v(&["A", "T", "<NON_REF>"]), true), "SNP");
        assert_eq!(variant_type(&v(&["A", "<NON_REF>"]), true), "NO_VARIATION");
        assert_eq!(variant_type(&v(&["AT", "A", "ATT"]), false), "INDEL");
        assert_eq!(variant_type(&v(&["AT", "GC"]), false), "MNP");
    }
}

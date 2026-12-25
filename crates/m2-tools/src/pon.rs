//! GATK `CreateSomaticPanelOfNormals` over a multi-sample VCF of normals called by Mutect2 in tumor-only mode
//! with `--max-mnp-distance 0`.

use crate::vcfio::{open_text, record_end};
use crate::Res;
use m2_filter::cmath::{beta_binomial_log_probability, binomial_probability, brent_argmax};
use m2_filter::jintrinsics;
use m2_filter::jmath::{self, stream_sum};
use m2_filter::vcf::parse_java_double;
use m2_genotype::javafmt::format_vcf_double;
use std::collections::HashMap;
use std::io::{BufRead, Write};
use std::path::PathBuf;

/// the prior probability that any given site has an artifact
const ARTIFACT_PRIOR: f64 = 0.001;
/// beta distribution for artifact allele fractions
const ARTIFACT_ALPHA: f64 = 1.0;
const ARTIFACT_BETA: f64 = 7.0;
const NEGLIGIBLE_ALLELE_FREQUENCY: f64 = 1.0e-8;

#[derive(Clone, Debug)]
pub struct PonArgs {
    /// `-V`: multi-sample VCF (plain or gzip/bgzip)
    pub variants: PathBuf,
    /// `-O`
    pub output: PathBuf,
    /// `--min-sample-count`
    pub min_sample_count: usize,
    /// `--germline-resource`
    pub germline_resource: Option<PathBuf>,
    /// `--max-germline-probability`
    pub max_germline_probability: f64,
    /// `-L`, `-XL`, `-ip`, `-ixp`, `-isr`, `-imr`: only the variants overlapping the intervals are traversed
    pub intervals: Vec<String>,
    pub exclude_intervals: Vec<String>,
    pub interval_padding: i64,
    pub interval_exclusion_padding: i64,
    pub interval_rules: crate::intervals::IntervalRules,
    /// `-R`: its dictionary is used for the intervals when the VCF header has no contig lines
    pub reference: Option<PathBuf>,
}

impl Default for PonArgs {
    fn default() -> Self {
        PonArgs { variants: PathBuf::new(), output: PathBuf::new(), min_sample_count: 2, germline_resource: None, max_germline_probability: 0.5, intervals: Vec::new(),
                  exclude_intervals: Vec::new(), interval_padding: 0, interval_exclusion_padding: 0, interval_rules: Default::default(), reference: None }
    }
}

/// `germlineProbability(alleleFrequency, altCount, totalCount)`
fn germline_probability(allele_frequency: f64, alt_count: i32, total_count: i32) -> f64 {
    if allele_frequency < NEGLIGIBLE_ALLELE_FREQUENCY || allele_frequency > 1.0 {
        return 0.0;
    }
    let het_prior = allele_frequency * (1.0 - allele_frequency) * 2.0;
    let hom_prior = allele_frequency * allele_frequency;
    let het_likelihood = binomial_probability(total_count, alt_count, 0.5);
    let hom_likelihood = binomial_probability(total_count, alt_count, 0.98);
    let artifact_likelihood = jintrinsics::exp(beta_binomial_log_probability(ARTIFACT_ALPHA, ARTIFACT_BETA, total_count, alt_count));
    let relative = [het_prior * het_likelihood + hom_prior * hom_likelihood, ARTIFACT_PRIOR * artifact_likelihood];
    if jmath::sum(&relative) < 0.0 {
        0.0
    } else {
        jmath::normalize_sum_to_one(&relative)[0]
    }
}

/// `fitBeta`: (alpha, beta)
fn fit_beta(alt_and_ref_counts: &[(i32, i32)]) -> (f64, f64) {
    let total_alt: i32 = alt_and_ref_counts.iter().fold(0i32, |a, p| a.wrapping_add(p.0));
    let total_ref: i32 = alt_and_ref_counts.iter().fold(0i32, |a, p| a.wrapping_add(p.1));
    let min = total_alt.min(total_ref);
    let base_alpha = (total_alt as f64 + 1.0) / (min + 1) as f64;
    let base_beta = (total_ref as f64 + 1.0) / (min + 1) as f64;
    let log_likelihood = |s: f64| -> f64 {
        let (alpha, beta) = (base_alpha * s, base_beta * s);
        stream_sum(alt_and_ref_counts.iter().map(|&(k, r)| beta_binomial_log_probability(alpha, beta, k + r, k)))
    };
    let scale = brent_argmax(log_likelihood, 0.01, 100.0, 1.0, 0.01, 0.1, 100);
    (base_alpha * scale, base_beta * scale)
}

/// The germline resource: per contig, (start, end, summed AF) sorted by start (file order among equals)
struct Germline {
    by_contig: HashMap<String, (Vec<(i64, i64, f64)>, i64)>,
}

impl Germline {
    fn load(path: &PathBuf) -> Res<Germline> {
        let mut by_contig: HashMap<String, (Vec<(i64, i64, f64)>, i64)> = HashMap::new();
        for line in open_text(path)?.lines() {
            let line = line.map_err(|e| format!("{}: {e}", path.display()))?;
            if line.starts_with('#') || line.is_empty() {
                continue;
            }
            let f: Vec<&str> = line.splitn(9, '\t').collect();
            if f.len() < 5 {
                return Err(format!("{}: malformed VCF line: {line}", path.display()).into());
            }
            let start: i64 = f[1].parse().map_err(|_| format!("{}: bad POS in: {line}", path.display()))?;
            let info = f.get(7).copied().unwrap_or("");
            let end = record_end(start, f[3], info);
            // Mutect2Engine.getAttributeAsDoubleList(vc, "AF", 0.0), summed
            let mut afs: Vec<f64> = Vec::new();
            if let Some(v) = crate::vcfio::info_value(info, "AF") {
                for x in v.split(',') {
                    afs.push(if x == "." { 0.0 } else { parse_java_double(x).ok_or_else(|| format!("{}: AF value {x} is not a number", path.display()))? });
                }
            }
            let e = by_contig.entry(f[0].to_string()).or_insert_with(|| (Vec::new(), 0));
            e.1 = e.1.max(end - start + 1);
            e.0.push((start, end, stream_sum(afs.into_iter())));
        }
        for v in by_contig.values_mut() {
            v.0.sort_by_key(|r| r.0);
        }
        Ok(Germline { by_contig })
    }

    /// AF of the first record overlapping [start, end], 0 without one
    fn af(&self, contig: &str, start: i64, end: i64) -> f64 {
        let Some((recs, max_span)) = self.by_contig.get(contig) else { return 0.0 };
        let from = recs.partition_point(|r| r.0 < start - max_span + 1);
        for r in &recs[from..] {
            if r.0 > end {
                break;
            }
            if r.1 >= start {
                return r.2;
            }
        }
        0.0
    }
}

/// `##contig` line as htsjdk rebuilds it from the sequence dictionary of the input header
fn contig_line(line: &str) -> String {
    let inner = line.trim_start_matches("##contig=<").trim_end_matches('>');
    let mut fields: Vec<(String, String)> = Vec::new();
    // split on commas outside quotes
    let (mut cur, mut quoted) = (String::new(), false);
    let mut parts = Vec::new();
    for c in inner.chars() {
        match c {
            '"' => quoted = !quoted,
            ',' if !quoted => {
                parts.push(std::mem::take(&mut cur));
                continue;
            }
            _ => {}
        }
        if c != '"' {
            cur.push(c);
        }
    }
    parts.push(cur);
    for p in parts {
        if let Some((k, v)) = p.split_once('=') {
            fields.push((k.to_string(), v.to_string()));
        }
    }
    let get = |k: &str| fields.iter().find(|f| f.0 == k).map(|f| f.1.clone());
    let mut s = format!("##contig=<ID={}", get("ID").unwrap_or_default());
    if let Some(l) = get("length") {
        s.push_str(&format!(",length={l}"));
    }
    if let Some(a) = get("assembly") {
        s.push_str(&format!(",assembly={a}"));
    }
    s.push('>');
    s
}

/// The traversal intervals of `-L` / `-XL` by contig name, sorted and disjoint; `None` without interval arguments.
/// The dictionary is that of the VCF header (`VariantWalkerBase.getBestAvailableSequenceDictionary`), else the reference's.
fn traversal_intervals(a: &PonArgs, contig_lines: &[String]) -> Res<Option<std::collections::HashMap<String, Vec<(i64, i64)>>>> {
    if a.intervals.is_empty() && a.exclude_intervals.is_empty() {
        return Ok(None);
    }
    let mut dict = m2_active::SeqDict { names: Vec::new(), lengths: Vec::new() };
    for l in contig_lines {
        let field = |k: &str| l.split(['<', ',', '>']).find_map(|f| f.strip_prefix(k));
        if let (Some(n), Some(len)) = (field("ID="), field("length=").and_then(|x| x.parse::<i64>().ok())) {
            dict.names.push(n.to_string());
            dict.lengths.push(len);
        }
    }
    if let (true, Some(r)) = (dict.names.is_empty(), &a.reference) {
        let fai = format!("{}.fai", r.display());
        for l in std::fs::read_to_string(&fai).map_err(|e| format!("{fai}: {e}"))?.lines() {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() >= 2 {
                dict.names.push(f[0].to_string());
                dict.lengths.push(f[1].parse()?);
            }
        }
    }
    if dict.names.is_empty() {
        return Err("A USER ERROR has occurred: We require a sequence dictionary from a reference, a source of reads, or a source of variants to process intervals.".into());
    }
    let header = m2_active::MergedHeader::from_headers(&[("@HD\tVN:1.6\n".to_string(), dict)]).map_err(|e| e.to_string())?;
    let locs = crate::intervals::resolve_with(&a.intervals, &a.exclude_intervals, a.interval_padding, a.interval_exclusion_padding, &header, a.interval_rules)?;
    let mut by_contig: std::collections::HashMap<String, Vec<(i64, i64)>> = std::collections::HashMap::new();
    for l in locs {
        by_contig.entry(header.seq_dict.names[l.tid as usize].clone()).or_default().push((l.start, l.end));
    }
    for v in by_contig.values_mut() {
        // overlapping-only merging can leave abutting intervals; overlap tests only need them sorted by start and end
        v.sort();
    }
    Ok(Some(by_contig))
}

/// Runs the tool; returns (records read, records written).
pub fn run_create_somatic_panel_of_normals(a: &PonArgs) -> Res<(usize, usize)> {
    let workspace = crate::gendb::workspace_of(&a.variants);
    if workspace.is_none() && (a.variants.to_string_lossy().starts_with("gendb.") || a.variants.is_dir()) {
        return Err("CreateSomaticPanelOfNormals: pass a GenomicsDB workspace on the local file system as -V gendb://path (cloud workspaces, gendb.gs:// and the like, are not read).".into());
    }
    let germline = match &a.germline_resource {
        Some(g) => Some(Germline::load(g)?),
        None => None,
    };
    let mut out: Box<dyn Write> = crate::vcfio::create_text(&a.output)?;
    let mut contigs: Vec<String> = Vec::new();
    let mut samples: Vec<String> = Vec::new();
    let mut header_written = false;
    let mut traversal: Option<std::collections::HashMap<String, Vec<(i64, i64)>>> = None;
    let (mut n_read, mut n_written) = (0usize, 0usize);
    let mut handle = |line: &str| -> Res<()> {
        if line.starts_with("##") {
            if line.starts_with("##contig=<") {
                contigs.push(contig_line(&line));
            }
            return Ok(());
        }
        if line.starts_with('#') {
            samples = line.split('\t').skip(9).map(str::to_string).collect();
            // onTraversalStart
            let mut h = vec!["##fileformat=VCFv4.2".to_string()];
            h.push("##INFO=<ID=BETA,Number=2,Type=Float,Description=\"Beta distribution parameters to fit artifact allele fractions\">".to_string());
            h.push("##INFO=<ID=FRACTION,Number=1,Type=Float,Description=\"Fraction of samples exhibiting artifact\">".to_string());
            h.extend(contigs.iter().cloned());
            let mut normals: Vec<String> = samples.iter().map(|s| format!("##normal_sample={s}")).collect();
            normals.sort_by(|x, y| x.encode_utf16().cmp(y.encode_utf16()));
            normals.dedup();
            h.extend(normals);
            h.push("##source=CreateSomaticPanelOfNormals".to_string());
            h.push("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO".to_string());
            for l in h {
                writeln!(out, "{l}")?;
            }
            header_written = true;
            traversal = traversal_intervals(a, &contigs)?;
            return Ok(());
        }
        if line.is_empty() {
            return Ok(());
        }
        if !header_written {
            return Err(format!("{}: no #CHROM header line", a.variants.display()).into());
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 8 {
            return Err(format!("{}: malformed VCF line: {line}", a.variants.display()).into());
        }
        let start: i64 = f[1].parse().map_err(|_| format!("{}: bad POS in: {line}", a.variants.display()))?;
        let end = record_end(start, f[3], f[7]);
        if let Some(t) = &traversal {
            // the intervals of a contig are sorted and disjoint: the first one ending at or after the start decides
            let hit = t.get(f[0]).is_some_and(|iv| iv.get(iv.partition_point(|x| x.1 < start)).is_some_and(|x| x.0 <= end));
            if !hit {
                return Ok(());
            }
        }
        n_read += 1;
        let alts: Vec<&str> = if f[4] == "." { Vec::new() } else { f[4].split(',').collect() };
        let n_alleles = 1 + alts.len();
        if n_alleles == 1 || (n_alleles == 2 && alts[0] == "*") {
            return Ok(());
        }
        let germline_af = germline.as_ref().map_or(0.0, |g| g.af(f[0], start, end));
        // the AD of every genotype (None = !hasAD)
        let ad_index = f.get(8).and_then(|fmt| fmt.split(':').position(|k| k == "AD"));
        let ads: Vec<Option<Vec<i32>>> = f
            .iter()
            .skip(9)
            .map(|g| {
                let v = g.split(':').nth(ad_index?)?;
                // htsjdk decodeInts: null if any element is not an integer
                v.split(',').map(|x| x.parse::<i32>().ok()).collect::<Option<Vec<i32>>>()
            })
            .collect();
        if ads.len() != samples.len() {
            return Err(format!("{}: {} genotypes for {} samples at {}:{}", a.variants.display(), ads.len(), samples.len(), f[0], start).into());
        }
        // (int) MathUtils.sum(g.getAD()) - AD[0]
        let total = |ad: &Vec<i32>| -> i32 { ad.iter().map(|&x| x as f64).sum::<f64>() as i32 };
        let alt_count = |ad: &Option<Vec<i32>>| -> i32 { ad.as_ref().map_or(0, |ad| total(ad) - ad[0]) };
        let variant_genotypes: Vec<&Option<Vec<i32>>> = if n_alleles > 2 {
            ads.iter().collect()
        } else {
            ads.iter()
                .filter(|ad| {
                    let k = alt_count(ad);
                    k != 0 && germline_probability(germline_af, k, total(ad.as_ref().unwrap())) < a.max_germline_probability
                })
                .collect()
        };
        if variant_genotypes.len() < a.min_sample_count {
            return Ok(());
        }
        let fraction = variant_genotypes.len() as f64 / samples.len() as f64;
        let counts: Vec<(i32, i32)> = variant_genotypes.iter().filter_map(|ad| ad.as_ref().map(|v| (total(v) - v[0], v[0]))).collect();
        let (alpha, beta) = fit_beta(&counts);
        writeln!(out, "{}\t{}\t.\t{}\t{}\t.\t.\tBETA={},{};FRACTION={}", f[0], start, f[3], f[4], format_vcf_double(alpha), format_vcf_double(beta), format_vcf_double(fraction))?;
        n_written += 1;
        Ok(())
    };
    match &workspace {
        Some(ws) => crate::gendb::for_each_line(ws, a.reference.as_deref(), &mut handle)?,
        None => {
            for line in open_text(&a.variants)?.lines() {
                handle(&line.map_err(|e| format!("{}: {e}", a.variants.display()))?)?;
            }
        }
    }
    if !header_written {
        return Err(format!("{}: no #CHROM header line", a.variants.display()).into());
    }
    out.flush()?;
    drop(out);
    Ok((n_read, n_written))
}

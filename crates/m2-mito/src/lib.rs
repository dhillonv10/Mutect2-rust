//! The two mitochondria-specific filtering tools of the GATK mitochondria pipeline (GATK 4.6.1.0,
//! `tools/walkers/mutect/filtering`): `NuMTFilterTool` and `MTLowHeteroplasmyFilterTool`. See NOTES.md.

use m2_filter::vcf::{self, Record, VcfFile};
use std::io::Write;
use std::path::Path;

pub type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

pub const POSSIBLE_NUMT_FILTER_NAME: &str = "possible_numt";
pub const LOW_HET_FILTER_NAME: &str = "mt_many_low_hets";
pub const NUMT_FILTER_LINE: &str = "##FILTER=<ID=possible_numt,Description=\"Allele depth is below expected coverage of NuMT in autosome\">";
pub const LOW_HET_FILTER_LINE: &str = "##FILTER=<ID=mt_many_low_hets,Description=\"All low heteroplasmy sites are filtered when at least x low het sites pass all other filters\">";
const AS_FILTER_STATUS_KEY: &str = "AS_FilterStatus";
const SITE_LEVEL_FILTERS: &str = "SITE";
/// `MTLowHeteroplasmyFilterTool.lowHetThreshold`. The field is `final` with a constant initializer, so javac
/// inlines it and `--low-het-threshold` has no effect in GATK 4.6.1.0.
pub const LOW_HET_THRESHOLD: f64 = 0.1;

/// `NuMTFilterTool.getMaxAltDepthCutoff`: `new PoissonDistribution(coverage * copies / 2).inverseCumulativeProbability(0.99)`,
/// the smallest `x` with `P(X <= x) >= 0.99`.
pub fn get_max_alt_depth_cutoff(max_numt_autosomal_copies: f64, median_autosomal_coverage: f64) -> i32 {
    let mean = median_autosomal_coverage * max_numt_autosomal_copies / 2.0;
    let p: f64 = 1.0 - 0.01;
    // commons-math bisects between Chebyshev bounds; the answer is the first x whose CDF reaches p
    let upper = (mean + (p / (1.0 - p)).sqrt() * mean.sqrt()).ceil() as i64;
    let ln_mean = mean.ln();
    let (mut sum, mut ln_fact) = (0.0f64, 0.0f64);
    for k in 0..=upper.max(0) {
        if k > 0 {
            ln_fact += (k as f64).ln();
        }
        sum += (-mean + k as f64 * ln_mean - ln_fact).exp();
        if sum >= p {
            return k as i32;
        }
    }
    upper.max(0) as i32
}

/// `AlleleFilterUtils.decodeASFilters`
fn decode_as_filters(vc: &Record) -> Vec<Vec<String>> {
    let raw = vc.attribute(AS_FILTER_STATUS_KEY).unwrap_or("").replace(['[', ']'], "");
    if raw.is_empty() {
        return Vec::new();
    }
    raw.split('|').map(|allele| if allele.is_empty() { Vec::new() } else { allele.split(',').map(|s| s.trim().to_string()).collect() }).collect()
}

/// `AlleleFilterUtils.getMergedASFilterString`
fn merged_as_filter_string(vc: &Record, is_filtered: &[bool], filter_name: &str) -> Res<String> {
    let allele_filters = decode_as_filters(vc);
    if is_filtered.len() != allele_filters.len() {
        return Err(format!("{}:{}: lists are not the same size ({} alternate alleles, {} entries in {AS_FILTER_STATUS_KEY}); GATK fails here too", vc.contig, vc.pos, is_filtered.len(), allele_filters.len()).into());
    }
    let updated: Vec<String> = allele_filters
        .into_iter()
        .zip(is_filtered)
        .map(|(mut filters, &filtered)| {
            if filtered {
                // addAlleleFilters
                if filters.is_empty() || (filters.len() == 1 && filters[0] == SITE_LEVEL_FILTERS) {
                    filters = vec![filter_name.to_string()];
                } else if !filters.iter().any(|f| f == filter_name) {
                    filters.push(filter_name.to_string());
                }
            }
            filters.join(",")
        })
        .collect();
    Ok(updated.join("|").replace(['[', ']'], ""))
}

/// `VariantContextBuilder.filter(name)` followed by `VCFEncoder`: the FILTER column with `name` added.
pub fn add_filter(current: &str, name: &str) -> String {
    let mut filters: Vec<&str> = if matches!(current, "." | "PASS" | "") { Vec::new() } else { current.split(';').collect() };
    if !filters.contains(&name) {
        filters.push(name);
    }
    filters.sort_by(|a, b| a.as_bytes().cmp(b.as_bytes()));
    filters.join(";")
}

fn is_not_filtered(vc: &Record) -> bool {
    matches!(vc.cols[6].as_str(), "." | "PASS" | "")
}

/// Writes one record with the site filter and/or the updated `AS_FilterStatus`.
fn write_record(w: &mut dyn Write, input: &VcfFile, vc: &Record, applied: Option<&[bool]>, filter_name: &str) -> Res<bool> {
    let mut info = vc.info.clone();
    let mut cols: Vec<&str> = vc.cols.iter().map(|s| s.as_str()).collect();
    let mut filter_str = String::new();
    let mut site_filtered = false;
    if let Some(applied) = applied {
        if !applied.contains(&false) {
            filter_str = add_filter(&vc.cols[6], filter_name);
            site_filtered = true;
        }
        if applied.contains(&true) {
            let merged = merged_as_filter_string(vc, applied, filter_name)?;
            match info.iter_mut().find(|(k, _)| k == AS_FILTER_STATUS_KEY) {
                Some(e) => e.1 = Some(merged),
                None => info.push((AS_FILTER_STATUS_KEY.to_string(), Some(merged))),
            }
        }
    }
    if site_filtered {
        cols[6] = &filter_str;
    }
    let info_str = vcf::encode_info(&info, &input.header.info);
    cols[7] = &info_str;
    writeln!(w, "{}", cols.join("\t"))?;
    Ok(site_filtered)
}

fn write_header(w: &mut dyn Write, input: &VcfFile, add: Vec<String>) -> Res<()> {
    for l in vcf::merged_sorted_header(&input.header.meta_lines, &[], &add) {
        writeln!(w, "{l}")?;
    }
    writeln!(w, "{}", input.header.chrom_line)?;
    Ok(())
}

#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct MitoSummary {
    pub records: usize,
    /// records that received the tool's site filter
    pub filtered: usize,
    /// NuMTFilterTool: the alt depth cutoff; MTLowHeteroplasmyFilterTool: unfiltered low-heteroplasmy sites
    pub statistic: i64,
}

/// `NuMTFilterTool`: alleles whose depth is below what `max_numt_autosomal_copies` autosomal copies would give
/// at the median autosomal coverage are possible NuMTs.
pub fn run_numt_filter(input: &VcfFile, median_autosomal_coverage: f64, max_numt_autosomal_copies: f64, extra_header_lines: &[String], out_vcf: &Path) -> Res<MitoSummary> {
    let cutoff = if max_numt_autosomal_copies > 0.0 && median_autosomal_coverage > 0.0 { get_max_alt_depth_cutoff(max_numt_autosomal_copies, median_autosomal_coverage) } else { 0 };
    let mut w = vcf::create_text(out_vcf).map_err(|e| format!("{}: {e}", out_vcf.display()))?;
    let mut add = vec![NUMT_FILTER_LINE.to_string()];
    add.extend(extra_header_lines.iter().cloned());
    write_header(&mut w, input, add)?;
    let mut summary = MitoSummary { records: input.records.len(), filtered: 0, statistic: cutoff as i64 };
    for vc in &input.records {
        // getDataByAllele over all alleles: the i-th AD value of every genotype that has AD
        let n_alt = vc.alt_alleles().len();
        let applied: Vec<bool> = (1..=n_alt)
            .map(|allele| vc.genotypes.iter().filter_map(|g| g.ad.as_ref()).filter_map(|ad| ad.get(allele).copied()).max().unwrap_or(0) < cutoff)
            .collect();
        if write_record(&mut w, input, vc, Some(&applied), POSSIBLE_NUMT_FILTER_NAME)? {
            summary.filtered += 1;
        }
    }
    w.flush()?;
    Ok(summary)
}

/// AF values of a genotype (`MTLowHeteroplasmyFilterTool.getData`; GATK throws when a genotype has no AF).
fn allele_fractions(vc: &Record, g: &vcf::Genotype) -> Res<Vec<f64>> {
    g.attr_as_double_array("AF", None, f64::MAX)?.ok_or_else(|| format!("{}:{}: sample {} has no AF (GATK fails here too)", vc.contig, vc.pos, g.sample).into())
}

/// `MTLowHeteroplasmyFilterTool`: if more than `max_allowed_low_hets` unfiltered sites have an allele fraction
/// below 0.1, every low-heteroplasmy allele is filtered.
pub fn run_low_heteroplasmy_filter(input: &VcfFile, max_allowed_low_hets: i64, extra_header_lines: &[String], out_vcf: &Path) -> Res<MitoSummary> {
    let mut unfiltered_low_het_sites = 0i64;
    for vc in &input.records {
        if is_not_filtered(vc) {
            let mut low = false;
            for g in &vc.genotypes {
                low |= allele_fractions(vc, g)?.iter().any(|&x| x < LOW_HET_THRESHOLD);
            }
            if low {
                unfiltered_low_het_sites += 1;
            }
        }
    }
    let failed_low_het = unfiltered_low_het_sites > max_allowed_low_hets;
    let mut w = vcf::create_text(out_vcf).map_err(|e| format!("{}: {e}", out_vcf.display()))?;
    let mut add = vec![LOW_HET_FILTER_LINE.to_string()];
    add.extend(extra_header_lines.iter().cloned());
    write_header(&mut w, input, add)?;
    let mut summary = MitoSummary { records: input.records.len(), filtered: 0, statistic: unfiltered_low_het_sites };
    for vc in &input.records {
        let applied = if failed_low_het {
            // getAltDataByAllele: the i-th AF value of every genotype that has AF belongs to the i-th alt allele
            let mut per_genotype: Vec<Vec<f64>> = Vec::new();
            for g in vc.genotypes.iter().filter(|g| g.attr("AF").is_some()) {
                per_genotype.push(allele_fractions(vc, g)?);
            }
            let applied: Vec<bool> = (0..vc.alt_alleles().len())
                .map(|i| per_genotype.iter().filter_map(|afs| afs.get(i).copied()).fold(None::<f64>, |m, x| Some(m.map_or(x, |m| if x > m { x } else { m }))).unwrap_or(0.0) < LOW_HET_THRESHOLD)
                .collect();
            Some(applied)
        } else {
            None
        };
        if write_record(&mut w, input, vc, applied.as_deref(), LOW_HET_FILTER_NAME)? {
            summary.filtered += 1;
        }
    }
    w.flush()?;
    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// the cases of GATK's NuMTFilterToolTest.cutoffData
    #[test]
    fn max_alt_depth_cutoff() {
        for (coverage, copies, expected) in [(10.0, 4.0, 31), (10.0, 5.0, 37), (22.0, 3.0, 47), (22.0, 4.0, 60), (22.0, 5.0, 73), (25.0, 3.0, 52), (25.0, 4.0, 67), (25.0, 5.0, 82), (27.0, 3.0, 56), (27.0, 4.0, 72), (27.0, 5.0, 87)] {
            assert_eq!(get_max_alt_depth_cutoff(copies, coverage), expected, "{coverage} {copies}");
        }
    }

    #[test]
    fn filter_column() {
        assert_eq!(add_filter("PASS", "possible_numt"), "possible_numt");
        assert_eq!(add_filter(".", "possible_numt"), "possible_numt");
        assert_eq!(add_filter("weak_evidence;base_qual", "mt_many_low_hets"), "base_qual;mt_many_low_hets;weak_evidence");
        assert_eq!(add_filter("possible_numt", "possible_numt"), "possible_numt");
    }
}

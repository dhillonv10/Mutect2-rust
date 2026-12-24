//! `LearnReadOrientationModel` and `LearnReadOrientationModelEngine` (tools/walkers/readorientation):
//! learns the read-orientation artifact priors from the `--f1r2-tar-gz` output of Mutect2
//! (or CollectF1R2Counts).

use crate::jmath;
use crate::orientation::{self, base_index, canonical_kmers, flat_prior, reverse_complement, ArtifactPrior, ArtifactPriorCollection, NUM_STATES};
use crate::vcf::Res;
use std::collections::HashMap;
use std::path::Path;

pub const DEFAULT_CONVERGENCE_THRESHOLD: f64 = 1e-4;
pub const DEFAULT_MAX_ITERATIONS: usize = 20;
/// `F1R2FilterConstants.DEFAULT_MAX_DEPTH`
pub const DEFAULT_MAX_DEPTH: usize = 200;

const ALT_TABLE_EXTENSION: &str = ".alt_table";
const ALT_HIST_EXTENSION: &str = ".alt_histogram";
const REF_HIST_EXTENSION: &str = ".ref_histogram";
pub const ARTIFACT_PRIOR_EXTENSION: &str = ".orientation_priors";

/// `AltSiteRecord` (alleles as base indices A, C, G, T = 0..3)
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AltSiteRecord {
    pub reference_context: String,
    pub ref_count: i32,
    pub alt_count: i32,
    pub ref_f1r2: i32,
    pub alt_f1r2: i32,
    pub alt_allele: usize,
}

impl AltSiteRecord {
    pub fn depth(&self) -> i32 {
        self.ref_count + self.alt_count
    }

    /// `getReverseComplementOfRecord()`
    pub fn reverse_complement_of_record(&self) -> AltSiteRecord {
        AltSiteRecord {
            reference_context: reverse_complement(&self.reference_context),
            ref_count: self.ref_count,
            alt_count: self.alt_count,
            ref_f1r2: self.ref_count - self.ref_f1r2,
            alt_f1r2: self.alt_count - self.alt_f1r2,
            alt_allele: 3 - self.alt_allele,
        }
    }
}

/// `AltSiteRecord.readAltSiteRecords`: (sample, records)
pub fn read_alt_site_records(text: &str, source: &str) -> Res<(String, Vec<AltSiteRecord>)> {
    let mut sample: Option<String> = None;
    let mut cols: Option<[usize; 6]> = None;
    let mut n_cols = 0;
    let mut records = Vec::new();
    for line in text.lines() {
        if let Some(c) = line.strip_prefix('#') {
            if let Some(kv) = c.strip_prefix("<METADATA>") {
                let mut it = kv.split('=');
                if let (Some("SAMPLE"), Some(v)) = (it.next(), it.next()) {
                    sample = Some(v.to_string());
                }
            }
            continue;
        }
        if line.is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        match cols {
            None => {
                let find = |name: &str| f.iter().position(|c| *c == name).ok_or_else(|| format!("{source}: missing column '{name}'"));
                cols = Some([find("context")?, find("ref_count")?, find("alt_count")?, find("ref_f1r2")?, find("alt_f1r2")?, find("alt")?]);
                n_cols = f.len();
            }
            Some(c) => {
                if f.len() != n_cols {
                    return Err(format!("{source}: malformed line: {line}").into());
                }
                let int = |i: usize| f[c[i]].parse::<i32>().map_err(|_| format!("{source}: '{}' is not an integer", f[c[i]]));
                let alt = f[c[5]];
                let alt_allele = if alt.len() == 1 { base_index(alt.as_bytes()[0]) } else { None }.ok_or_else(|| format!("{source}: altAllele must be one of {{A,C,G,T}} but got {alt}"))?;
                records.push(AltSiteRecord { reference_context: f[c[0]].to_string(), ref_count: int(1)?, alt_count: int(2)?, ref_f1r2: int(3)?, alt_f1r2: int(4)?, alt_allele });
            }
        }
    }
    if cols.is_none() {
        return Err(format!("{source}: no column header line").into());
    }
    let sample = sample.ok_or_else(|| format!("{source}: no SAMPLE metadata"))?;
    Ok((sample, records))
}

/// A htsjdk `Histogram<Integer>` with bins `1..=len` (`values[d - 1]` = count at depth `d`).
#[derive(Clone, Debug)]
pub struct Histogram {
    pub label: String,
    pub values: Vec<f64>,
}

impl Histogram {
    fn empty(label: &str, max_depth: usize) -> Histogram {
        Histogram { label: label.to_string(), values: vec![0.0; max_depth] }
    }

    /// `getSumOfValues()`
    fn sum_of_values(&self) -> f64 {
        let mut s = 0.0;
        for v in &self.values {
            s += v;
        }
        s
    }
}

/// htsjdk `MetricsFile.read`: (first header = sample name, histograms)
pub fn read_metrics_file(text: &str, source: &str) -> Res<(String, Vec<Histogram>)> {
    let mut lines = text.lines().peekable();
    let mut headers: Vec<String> = Vec::new();
    let mut histograms: Vec<Histogram> = Vec::new();
    let mut keys_seen: Vec<i64> = Vec::new();
    while let Some(line) = lines.next() {
        if line.starts_with("## HISTOGRAM") {
            let labels = lines.next().ok_or_else(|| format!("{source}: truncated histogram section"))?;
            let labels: Vec<&str> = labels.split('\t').collect();
            histograms = labels[1..].iter().map(|l| Histogram { label: l.to_string(), values: Vec::new() }).collect();
            for row in lines.by_ref() {
                if row.trim().is_empty() {
                    continue;
                }
                let f: Vec<&str> = row.split('\t').collect();
                if f.len() != labels.len() {
                    return Err(format!("{source}: malformed histogram line: {row}").into());
                }
                let key: i64 = f[0].parse().map_err(|_| format!("{source}: bad histogram bin '{}'", f[0]))?;
                keys_seen.push(key);
                for (h, v) in histograms.iter_mut().zip(&f[1..]) {
                    h.values.push(crate::vcf::parse_java_double(v).ok_or_else(|| format!("{source}: bad histogram value '{v}'"))?);
                }
            }
            break;
        } else if line.starts_with("## ") {
            // a header: class name line followed by its "# value" line
            if let Some(v) = lines.peek() {
                if let Some(val) = v.strip_prefix("# ") {
                    headers.push(val.to_string());
                    lines.next();
                }
            }
        }
    }
    // bins must be exactly 1..=n (GATK prefills every bin up to the maximum depth)
    if keys_seen.iter().enumerate().any(|(i, &k)| k != i as i64 + 1) {
        return Err(format!("{source}: histogram bins are not 1..n").into());
    }
    let sample = headers.into_iter().next().ok_or_else(|| format!("{source}: metrics file without a header"))?;
    Ok((sample, histograms))
}

/// `sumHistogramsFromFiles`
fn sum_histograms_from_files(files: Vec<Vec<Histogram>>, is_ref: bool, max_depth: usize) -> Res<Vec<Histogram>> {
    let mut it = files.into_iter();
    let Some(mut list) = it.next() else { return Ok(Vec::new()) };
    let all = orientation::all_kmers();
    if is_ref {
        if list.len() != all.len() {
            return Err("The list of ref histograms need to include all kmers as enforced by CollectF1R2Counts".into());
        }
        if list.iter().any(|h| !all.contains(&h.label)) {
            return Err("a histogram contains an unsupported, non-kmer header".into());
        }
    } else if list.len() != all.len() * 6 {
        return Err("The list of alt histograms missing some (kmer, alt allele, f1r2) triple".into());
    }
    for other in it {
        for h in other {
            let target = list.iter_mut().find(|t| t.label == h.label).ok_or_else(|| format!("Missing histogram header for: {}", h.label))?;
            if target.values.len() < h.values.len() {
                target.values.resize(h.values.len(), 0.0);
            }
            for (t, v) in target.values.iter_mut().zip(&h.values) {
                *t += v;
            }
        }
    }
    // [tools] an archive collected with another --f1r2-max-depth: GATK adds the bins it finds to histograms
    // prefilled with --max-depth bins; the EM reads the first --max-depth bins, the example counts all of them
    for h in &mut list {
        if h.values.len() < max_depth {
            h.values.resize(max_depth, 0.0);
        }
    }
    Ok(list)
}

const ORIENTATIONS: [&str; 2] = ["F1R2", "F2R1"];
const BASES: [char; 4] = ['A', 'C', 'G', 'T'];

fn triplet_to_label(context: &str, alt: usize, orientation: usize) -> String {
    format!("{context}_{}_{}", BASES[alt], ORIENTATIONS[orientation])
}

/// `combineAltDepthOneHistogramWithRC`: (alt allele, orientation, histogram) per combined histogram
fn combine_alt_depth_one_histogram_with_rc(ref_context: &str, alt: &[&Histogram], alt_rc: &[&Histogram], max_depth: usize) -> Vec<(usize, usize, Histogram)> {
    if alt.is_empty() && alt_rc.is_empty() {
        return Vec::new();
    }
    let middle = base_index(ref_context.as_bytes()[1]).unwrap();
    let rc_context = reverse_complement(ref_context);
    let mut out = Vec::with_capacity(6);
    for alt_allele in 0..4 {
        if alt_allele == middle {
            continue;
        }
        let alt_allele_rc = 3 - alt_allele;
        for orientation in 0..2 {
            let other = 1 - orientation;
            let label = triplet_to_label(ref_context, alt_allele, orientation);
            let label_rc = triplet_to_label(&rc_context, alt_allele_rc, other);
            let h = alt.iter().find(|h| h.label == label);
            let h_rc = alt_rc.iter().find(|h| h.label == label_rc);
            let bins = max_depth.max(h.map_or(0, |h| h.values.len())).max(h_rc.map_or(0, |h| h.values.len()));
            let mut combined = Histogram::empty(&label, bins);
            for d in 0..bins {
                let new_count = h.map_or(0.0, |h| h.values.get(d).copied().unwrap_or(0.0)) + h_rc.map_or(0.0, |h| h.values.get(d).copied().unwrap_or(0.0));
                combined.values[d] += new_count;
            }
            out.push((alt_allele, orientation, combined));
        }
    }
    out
}

/// `LearnReadOrientationModelEngine`
pub struct LearnReadOrientationModelEngine<'a> {
    reference_context: String,
    ref_allele: usize,
    ref_histogram: &'a Histogram,
    alt_depth_one_histograms: &'a [(usize, usize, Histogram)],
    alt_design_matrix: &'a [AltSiteRecord],
    convergence_threshold: f64,
    max_em_iterations: usize,
    max_depth: usize,
    pub num_alt_examples: i32,
    pub num_ref_examples: i32,
    pub num_iterations: usize,
}

impl<'a> LearnReadOrientationModelEngine<'a> {
    pub fn new(ref_histogram: &'a Histogram, alt_depth_one_histograms: &'a [(usize, usize, Histogram)], alt_design_matrix: &'a [AltSiteRecord], convergence_threshold: f64, max_em_iterations: usize, max_depth: usize) -> Res<Self> {
        let reference_context = ref_histogram.label.clone();
        if reference_context.len() != 3 {
            return Err(format!("reference context must have length 3 but got {reference_context}").into());
        }
        let ref_allele = base_index(reference_context.as_bytes()[1]).ok_or_else(|| format!("bad reference context {reference_context}"))?;
        let mut hist_alt: i32 = 0;
        for (_, _, h) in alt_depth_one_histograms {
            hist_alt = hist_alt.wrapping_add(h.sum_of_values() as i32);
        }
        Ok(LearnReadOrientationModelEngine {
            reference_context,
            ref_allele,
            ref_histogram,
            alt_depth_one_histograms,
            alt_design_matrix,
            convergence_threshold,
            max_em_iterations,
            max_depth,
            num_alt_examples: (alt_design_matrix.len() as i32).wrapping_add(hist_alt),
            num_ref_examples: ref_histogram.sum_of_values() as i32,
            num_iterations: 0,
        })
    }

    /// `learnPriorForArtifactStates()`
    pub fn learn_prior_for_artifact_states(&mut self) -> ArtifactPrior {
        let pseudocounts = flat_prior(self.ref_allele);
        let mut state_prior = pseudocounts;
        let n = self.alt_design_matrix.len();
        let mut ref_resp: Vec<[f64; NUM_STATES]> = vec![[0.0; NUM_STATES]; self.max_depth];
        let mut alt_resp: Vec<[f64; NUM_STATES]> = vec![[0.0; NUM_STATES]; n];
        // responsibilitiesOfAltDepth1Sites: [depth - 1][alt allele][orientation]
        let mut depth1_resp: Vec<[[[f64; NUM_STATES]; 2]; 4]> = vec![[[[0.0; NUM_STATES]; 2]; 4]; self.max_depth];
        let to_arr = |v: Vec<f64>| -> [f64; NUM_STATES] {
            let mut a = [0.0; NUM_STATES];
            a.copy_from_slice(&v);
            a
        };
        // The beta-binomial terms of computeLogPosterior do not depend on the prior; computeResponsibilities
        // is memoised per distinct (alt allele, depth, alt depth, alt F1R2) within an E step.
        loop {
            let old_state_prior = state_prior;
            // E step
            for i in 0..self.max_depth {
                ref_resp[i] = to_arr(orientation::compute_responsibilities(self.ref_allele, self.ref_allele, 0, 0, i as i32 + 1, &state_prior, false));
            }
            let mut memo: HashMap<(usize, i32, i32, i32), [f64; NUM_STATES]> = HashMap::new();
            for (row, example) in alt_resp.iter_mut().zip(self.alt_design_matrix) {
                let key = (example.alt_allele, example.depth(), example.alt_count, example.alt_f1r2);
                *row = *memo.entry(key).or_insert_with(|| to_arr(orientation::compute_responsibilities(self.ref_allele, example.alt_allele, example.alt_count, example.alt_f1r2, example.depth(), &state_prior, false)));
            }
            for i in 0..self.max_depth {
                for alt_allele in 0..4 {
                    if alt_allele == self.ref_allele {
                        continue;
                    }
                    for o in 0..2 {
                        let f1r2_depth = if o == 0 { 1 } else { 0 };
                        depth1_resp[i][alt_allele][o] = to_arr(orientation::compute_responsibilities(self.ref_allele, alt_allele, 1, f1r2_depth, i as i32 + 1, &state_prior, false));
                    }
                }
            }
            // M step
            let mut effective_alt_counts_from_design_matrix = alt_resp[0];
            for row in &alt_resp[1..] {
                for s in 0..NUM_STATES {
                    effective_alt_counts_from_design_matrix[s] += row[s];
                }
            }
            let mut effective_alt_counts_from_histograms = [0.0; NUM_STATES];
            for (alt_allele, o, histogram) in self.alt_depth_one_histograms {
                let mut e = [0.0; NUM_STATES];
                for i in 0..self.max_depth {
                    let r = &depth1_resp[i][*alt_allele][*o];
                    for s in 0..NUM_STATES {
                        let scaled = r[s] * histogram.values[i];
                        if i == 0 {
                            e[s] = scaled;
                        } else {
                            e[s] += scaled;
                        }
                    }
                }
                for s in 0..NUM_STATES {
                    effective_alt_counts_from_histograms[s] += e[s];
                }
            }
            let mut effective_ref_counts = [0.0; NUM_STATES];
            for i in 0..self.max_depth {
                for s in 0..NUM_STATES {
                    let scaled = ref_resp[i][s] * self.ref_histogram.values[i];
                    if i == 0 {
                        effective_ref_counts[s] = scaled;
                    } else {
                        effective_ref_counts[s] += scaled;
                    }
                }
            }
            let mut with_pseudo = [0.0; NUM_STATES];
            for s in 0..NUM_STATES {
                let effective_alt = effective_alt_counts_from_design_matrix[s] + effective_alt_counts_from_histograms[s];
                with_pseudo[s] = (effective_alt + effective_ref_counts[s]) + pseudocounts[s];
            }
            state_prior = to_arr(jmath::normalize_sum_to_one(&with_pseudo));

            // MathArrays.distance
            let mut sum = 0.0;
            for s in 0..NUM_STATES {
                let dp = old_state_prior[s] - state_prior[s];
                sum += dp * dp;
            }
            let l2_distance = sum.sqrt();
            self.num_iterations += 1;
            if !(l2_distance > self.convergence_threshold && self.num_iterations < self.max_em_iterations) {
                break;
            }
        }
        ArtifactPrior { reference_context: self.reference_context.clone(), pi: state_prior, num_examples: self.num_alt_examples.wrapping_add(self.num_ref_examples), num_alt_examples: self.num_alt_examples }
    }
}

/// `IOUtils.urlEncode` (`URLEncoder.encode(s, "UTF-8")`)
pub fn url_encode(s: &str) -> String {
    let mut out = String::new();
    for b in s.bytes() {
        match b {
            b'a'..=b'z' | b'A'..=b'Z' | b'0'..=b'9' | b'.' | b'-' | b'*' | b'_' => out.push(b as char),
            b' ' => out.push('+'),
            _ => out.push_str(&format!("%{b:02X}")),
        }
    }
    out
}

/// Options of `LearnReadOrientationModel`
#[derive(Clone, Copy, Debug)]
pub struct LearnParams {
    pub convergence_threshold: f64,
    pub max_em_iterations: usize,
    pub max_depth: usize,
}

impl Default for LearnParams {
    fn default() -> Self {
        LearnParams { convergence_threshold: DEFAULT_CONVERGENCE_THRESHOLD, max_em_iterations: DEFAULT_MAX_ITERATIONS, max_depth: DEFAULT_MAX_DEPTH }
    }
}

/// One line per learned context, for logging.
pub type LearnLog = Vec<String>;

/// `LearnReadOrientationModel.doWork` on already-extracted files: `inputs[t]` are the `(name, contents)`
/// entries of the t-th input tar. Returns the prior collection of every sample, sorted by sample name.
pub fn learn_read_orientation_model(inputs: &[Vec<(String, Vec<u8>)>], p: &LearnParams) -> Res<(Vec<ArtifactPriorCollection>, LearnLog)> {
    let mut ref_files: Vec<(String, Vec<Histogram>)> = Vec::new();
    let mut alt_files: Vec<(String, Vec<Histogram>)> = Vec::new();
    // recordsBySample, in order of first appearance
    let mut records_by_sample: Vec<(String, Vec<AltSiteRecord>)> = Vec::new();
    for tar in inputs {
        for (name, content) in tar {
            let text = || String::from_utf8_lossy(content);
            if name.ends_with(REF_HIST_EXTENSION) {
                ref_files.push(read_metrics_file(&text(), name)?);
            } else if name.ends_with(ALT_HIST_EXTENSION) {
                alt_files.push(read_metrics_file(&text(), name)?);
            } else if name.ends_with(ALT_TABLE_EXTENSION) {
                let (sample, records) = read_alt_site_records(&text(), name)?;
                match records_by_sample.iter_mut().find(|(s, _)| *s == sample) {
                    Some((_, r)) => r.extend(records),
                    None => records_by_sample.push((sample, records)),
                }
            }
        }
    }
    let group = |files: Vec<(String, Vec<Histogram>)>| -> Vec<(String, Vec<Vec<Histogram>>)> {
        let mut out: Vec<(String, Vec<Vec<Histogram>>)> = Vec::new();
        for (sample, h) in files {
            match out.iter_mut().find(|(s, _)| *s == sample) {
                Some((_, l)) => l.push(h),
                None => out.push((sample, vec![h])),
            }
        }
        out
    };
    let ref_by_sample = group(ref_files);
    let alt_by_sample = group(alt_files);
    if !alt_by_sample.is_empty() {
        let same = ref_by_sample.iter().all(|(s, _)| alt_by_sample.iter().any(|(a, _)| a == s)) && alt_by_sample.iter().all(|(s, _)| ref_by_sample.iter().any(|(a, _)| a == s));
        if !same {
            return Err("ref and alt histograms must have same samples".into());
        }
        if ref_by_sample.iter().any(|(s, l)| alt_by_sample.iter().find(|(a, _)| a == s).unwrap().1.len() != l.len()) {
            return Err("Each sample must have the same number of alt and ref histograms".into());
        }
    }
    let mut ref_histograms_by_sample: HashMap<String, Vec<Histogram>> = HashMap::new();
    for (s, l) in ref_by_sample {
        ref_histograms_by_sample.insert(s, sum_histograms_from_files(l, true, p.max_depth)?);
    }
    let mut alt_histograms_by_sample: HashMap<String, Vec<Histogram>> = HashMap::new();
    for (s, l) in alt_by_sample {
        alt_histograms_by_sample.insert(s, sum_histograms_from_files(l, false, p.max_depth)?);
    }

    let mut log = Vec::new();
    let mut collections = Vec::new();
    for (sample, records) in records_by_sample {
        let ref_histograms = ref_histograms_by_sample.get(&sample).ok_or_else(|| format!("no ref histograms for sample {sample}"))?;
        let empty: Vec<Histogram> = Vec::new();
        let alt_histograms = alt_histograms_by_sample.get(&sample).unwrap_or(&empty);
        // groupingBy(AltSiteRecord::getReferenceContext), preserving record order
        let mut by_context: HashMap<String, Vec<AltSiteRecord>> = HashMap::new();
        for r in records {
            match by_context.get_mut(&r.reference_context) {
                Some(v) => v.push(r),
                None => {
                    by_context.insert(r.reference_context.clone(), vec![r]);
                }
            }
        }
        let mut collection = ArtifactPriorCollection::new(&sample);
        for ref_context in canonical_kmers() {
            let rc = reverse_complement(&ref_context);
            let zero = Histogram::empty("", p.max_depth);
            let h = ref_histograms.iter().find(|h| h.label == ref_context).unwrap_or(&zero);
            let h_rc = ref_histograms.iter().find(|h| h.label == rc).unwrap_or(&zero);
            // combineRefHistogramWithRC
            let bins = p.max_depth.max(h.values.len()).max(h_rc.values.len());
            let mut combined_ref = Histogram::empty(&ref_context, bins);
            for d in 0..bins {
                let new_count = h.values.get(d).copied().unwrap_or(0.0) + h_rc.values.get(d).copied().unwrap_or(0.0);
                combined_ref.values[d] += new_count;
            }
            let alt_for_context: Vec<&Histogram> = alt_histograms.iter().filter(|h| h.label.starts_with(&ref_context)).collect();
            let alt_rev_comp: Vec<&Histogram> = alt_histograms.iter().filter(|h| h.label.starts_with(&rc)).collect();
            let combined_alt = combine_alt_depth_one_histogram_with_rc(&ref_context, &alt_for_context, &alt_rev_comp, p.max_depth);

            // mergeDesignMatrices
            let mut alt_design_matrix = by_context.remove(&ref_context).unwrap_or_default();
            if let Some(rev) = by_context.get(&rc) {
                alt_design_matrix.extend(rev.iter().map(|r| r.reverse_complement_of_record()));
            }
            if combined_ref.sum_of_values() == 0.0 || alt_design_matrix.is_empty() {
                log.push(format!("Skipping the reference context {ref_context} as we didn't find either the ref or alt table for the context"));
                continue;
            }
            let mut engine = LearnReadOrientationModelEngine::new(&combined_ref, &combined_alt, &alt_design_matrix, p.convergence_threshold, p.max_em_iterations, p.max_depth)?;
            let prior = engine.learn_prior_for_artifact_states();
            if engine.num_iterations == p.max_em_iterations {
                log.push(format!("Context {ref_context}: with {} ref and {} alt examples, EM failed to converge within {} steps", engine.num_ref_examples, engine.num_alt_examples, p.max_em_iterations));
            } else {
                log.push(format!("Context {ref_context}: with {} ref and {} alt examples, EM converged in {} steps", engine.num_ref_examples, engine.num_alt_examples, engine.num_iterations));
            }
            collection.set(prior)?;
        }
        collections.push(collection);
    }
    collections.sort_by(|a, b| a.sample.cmp(&b.sample));
    Ok((collections, log))
}

/// The whole tool: reads the input tar.gz files and writes the output tar.gz of `.orientation_priors` tables.
pub fn run_learn_read_orientation_model(input_tar_gzs: &[std::path::PathBuf], output_tar_gz: &Path, p: &LearnParams) -> Res<LearnLog> {
    if !output_tar_gz.to_string_lossy().ends_with(".tar.gz") {
        return Err("Output file must end in .tar.gz".into());
    }
    let mut inputs = Vec::new();
    for t in input_tar_gzs {
        inputs.push(crate::tar::read_tar_gz(t)?);
    }
    let (collections, log) = learn_read_orientation_model(&inputs, p)?;
    let files: Vec<(String, Vec<u8>)> = collections.iter().map(|c| (format!("{}{ARTIFACT_PRIOR_EXTENSION}", url_encode(&c.sample)), c.to_table_text().into_bytes())).collect();
    crate::tar::write_tar_gz(output_tar_gz, &files)?;
    Ok(log)
}

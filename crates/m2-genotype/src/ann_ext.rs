//! `VariantAnnotatorEngine.annotateContext` for a non-default annotation set (`--annotation`, `--annotation-group`,
//! `--annotations-to-exclude`, `--enable-all-annotations`, `--disable-tool-default-annotations`): every annotation
//! GATK 4.6.1.0 can run under Mutect2. The default set keeps using `annotations::annotate_context` alone.
//!
//! Engine semantics that matter here: genotype annotations run first and the INFO annotations see the annotated
//! genotypes (so FS / SOR use the `SB` field when StrandBiasBySample is on, and the allele-specific strand tests then
//! return nothing); the allele order of the likelihoods handed to the annotations is the iteration order of a Java
//! `HashMap<Allele, ..>` (visible in BQHIST and DD / DF).

use crate::allele::VAllele;
use crate::ann_config::{Ann, AnnotationConfig};
use crate::ann_stats;
use crate::annotations::{self, AnnotationData};
use crate::javafmt::format_fixed;
use crate::record::{Genotype, Value, VariantRecord};
use m2_core::haplotype::EventMap;
use m2_core::read_utils;
use m2_core::types::{CigarOp, Read};
use m2_likelihood::BestAllele;
use m2_math::mathutils;
use m2_math::somatic_likelihoods::{LogLikelihoodMatrix, allele_fractions_posterior};
use std::collections::{BTreeMap, HashMap};
use std::sync::Mutex;

/// What the extended annotations need besides [`AnnotationData`].
pub struct ExtInput<'a> {
    pub cfg: &'a AnnotationConfig,
    /// TLOD of the alternate alleles (OriginalAlignment)
    pub tumor_lods: &'a [f64],
    /// per sample: the AD `SomaticGenotypingEngine.addGenotypes` sets (rounded effective counts), which stays when
    /// DepthPerAlleleBySample is off
    pub effective_ad: &'a [Vec<i32>],
    /// per haplotype: number of fragments whose best haplotype it is (AssemblyComplexity)
    pub hap_support_counts: &'a [i32],
    /// per haplotype: its bases, its event map and whether it is the reference haplotype
    pub hap_bases: &'a [Vec<u8>],
    pub event_maps: &'a [EventMap],
    pub ref_hap_index: Option<usize>,
    pub sample_names: &'a [String],
}

/// `new DecimalFormat(pattern)` with `max_frac` optional fraction digits (`#.##`, `#.####`), HALF_EVEN.
pub fn decimal_format(x: f64, max_frac: usize) -> String {
    if x.is_nan() { return "NaN".to_string(); }
    if x.is_infinite() { return if x > 0.0 { "\u{221e}".to_string() } else { "-\u{221e}".to_string() }; }
    let mut s = format!("{:.*}", max_frac, x.abs());
    if s.contains('.') { while s.ends_with('0') { s.pop(); } if s.ends_with('.') { s.pop(); } }
    if x.is_sign_negative() { format!("-{s}") } else { s }
}

/// Java `Float.toString` of `k / 10` style values (GcContent).
fn java_float(f: f32) -> String { let s = format!("{}", f); if s.contains('.') || s.contains('e') { s } else { format!("{s}.0") } }

fn fmt2(x: f64) -> String { if x.is_nan() { "NaN".into() } else if x.is_infinite() { if x > 0.0 { "Infinity".into() } else { "-Infinity".into() } } else { format_fixed(x, 2) } }

fn hard_clipped_bases(read: &Read) -> f64 {
    let lead: u32 = read.cigar.iter().take_while(|e| e.op == CigarOp::H).map(|e| e.len).sum();
    let trail: u32 = if read.cigar.len() > 1 { read.cigar.iter().rev().take_while(|e| e.op == CigarOp::H).map(|e| e.len).sum() } else { 0 };
    (lead + trail) as f64
}

struct Informative<'a> { allele: usize, read: &'a Read, likelihood: f64 }

/// AllelePseudoDepth with the default `--dirichlet-keep-prior-in-count false` depends on what GATK processed
/// before: its cached prior array is zeroed the first time a sample without reads is annotated at a site with that
/// many alleles (`posteriors = prior; ...; posteriors[i] -= prior[i]`). Both outcomes are computed during
/// annotation and the right one is chosen when the records are written in order.
const APD_MARK: &str = "\u{1}APD";

fn apd_state() -> &'static Mutex<HashMap<usize, bool>> {
    static S: std::sync::OnceLock<Mutex<HashMap<usize, bool>>> = std::sync::OnceLock::new();
    S.get_or_init(|| Mutex::new(HashMap::new()))
}

/// Forget the AllelePseudoDepth history (start of a run).
pub fn reset_apd_state() { apd_state().lock().unwrap().clear(); }

/// Resolve the DD / DF values of one genotype at write time (records must be formatted in output order).
/// `None` if the genotype carries plain values.
pub fn resolve_apd(g: &Genotype) -> Option<(String, String)> {
    let Some(Value::Str(s)) = g.attributes.get("DD") else { return None };
    let rest = s.strip_prefix(APD_MARK)?;
    let f: Vec<&str> = rest.split('|').collect();
    // n alleles | empty sample? | dd, df with the intact prior | dd, df with the zeroed prior
    let n: usize = f[0].parse().unwrap();
    let empty = f[1] == "1";
    let mut st = apd_state().lock().unwrap();
    let zeroed = st.get(&n).copied().unwrap_or(false);
    let out = if zeroed { (f[4].to_string(), f[5].to_string()) } else { (f[2].to_string(), f[3].to_string()) };
    if empty { st.insert(n, true); }
    Some(out)
}

fn allele_pseudo_depth(g: &mut Genotype, data: &AnnotationData, s: usize, order: &[usize], cfg: &AnnotationConfig) {
    let n = order.len();
    if n <= 1 { return; }
    let a = &cfg.args;
    let sm = data.read_likelihoods.sample_matrix(s);
    let n_reads = sm.evidence_count();
    let join = |v: &[f64], d: usize| v.iter().map(|&x| decimal_format(x, d)).collect::<Vec<_>>().join(",");
    let compute = |prior_value: f64| -> (String, String) {
        let prior = vec![prior_value; n];
        let mut posteriors = if n_reads == 0 { prior.clone() } else {
            let mut m = LogLikelihoodMatrix::new(n, n_reads);
            for (row, &al) in order.iter().enumerate() { m.data[row * n_reads..(row + 1) * n_reads].copy_from_slice(sm.allele_likelihoods(al)); }
            let decay = a.pseudo_count_weight_decay_rate;
            let weights: Option<Vec<f64>> = if decay == 0.0 { None } else {
                Some((0..n_reads).map(|i| {
                    let mut best = m.data[i];
                    let mut second = f64::NEG_INFINITY;
                    for j in 1..n {
                        let val = m.data[j * n_reads + i];
                        if val > best { second = best; best = val; } else if val > second { second = val; }
                    }
                    let w = 1.0 - 10f64.powf(second - best);
                    if decay != 1.0 { w.powf(decay) } else { w }
                }).collect())
            };
            allele_fractions_posterior(&m, &prior, weights.as_deref())
        };
        let frequencies: Vec<f64> = { let sum: f64 = mathutils::sum(&posteriors); posteriors.iter().map(|&x| x / sum).collect() };
        if !a.dirichlet_keep_prior_in_count { for p in posteriors.iter_mut() { *p -= prior_value; } }
        (join(&posteriors, 2), join(&frequencies, 4))
    };
    let (dd, df) = compute(a.dirichlet_prior_pseudo_count);
    if a.dirichlet_keep_prior_in_count {
        g.attributes.insert("DD".to_string(), Value::Str(dd));
        g.attributes.insert("DF".to_string(), Value::Str(df));
    } else {
        let (dd0, df0) = compute(0.0);
        g.attributes.insert("DD".to_string(), Value::Str(format!("{APD_MARK}{n}|{}|{dd}|{df}|{dd0}|{df0}", (n_reads == 0) as u8)));
        g.attributes.insert("DF".to_string(), Value::Str(APD_MARK.to_string()));
    }
}

/// `VariantAnnotatorEngine.annotateContext` for the annotation set of `x.cfg`. `rec` carries GT / AF and the INFO
/// fields of `callMutations` (POPAF, TLOD, ...).
pub fn annotate_context_ext(rec: &mut VariantRecord, data: &AnnotationData, x: &ExtInput) {
    let cfg = x.cfg;
    let n_alleles = rec.alleles.len();
    let n_samples = rec.genotypes.len();
    let (vc_start, vc_end) = (rec.start, rec.end);
    // allele order of the likelihoods: iteration order of Java's HashMap<Allele, List<Allele>>
    let order = ann_stats::java_hashmap_order(&rec.alleles.iter().map(ann_stats::java_allele_hash).collect::<Vec<_>>());

    // the default annotations, computed once and copied over if enabled
    let mut scratch = rec.clone();
    annotations::annotate_context(&mut scratch, data);

    // ---- genotype annotations
    for s in 0..n_samples {
        let sg = &scratch.genotypes[s];
        let g = &mut rec.genotypes[s];
        g.ad = if cfg.has(Ann::DepthPerAlleleBySample) { sg.ad.clone() } else { Some(x.effective_ad[s].clone()) };
        if cfg.has(Ann::DepthPerSampleHC) { g.dp = sg.dp; }
        let mut copy = |on: bool, key: &str| if on { if let Some(v) = sg.attributes.get(key) { g.attributes.insert(key.to_string(), v.clone()); } };
        copy(cfg.has(Ann::StrandBiasBySample), "SB");
        copy(cfg.has(Ann::FragmentDepthPerAlleleBySample), "FAD");
        copy(cfg.has(Ann::OrientationBiasReadCounts), "F1R2");
        copy(cfg.has(Ann::OrientationBiasReadCounts), "F2R1");
        if cfg.has(Ann::AllelePseudoDepth) { allele_pseudo_depth(g, data, s, &order, cfg); }
    }

    // ---- INFO annotations
    let mut info: BTreeMap<String, Value> = BTreeMap::new();
    {
        let mut copy = |on: bool, key: &str| if on { if let Some(v) = scratch.info.get(key) { info.insert(key.to_string(), v.clone()); } };
        copy(cfg.has(Ann::Coverage), "DP");
        copy(cfg.has(Ann::BaseQuality), "MBQ");
        copy(cfg.has(Ann::FragmentLength), "MFRL");
        copy(cfg.has(Ann::MappingQuality), "MMQ");
        copy(cfg.has(Ann::ReadPosition), "MPOS");
        copy(cfg.has(Ann::AS_StrandBiasMutectAnnotation), "AS_SB_TABLE");
        for k in ["STR", "RU", "RPA"] { copy(cfg.has(Ann::TandemRepeat), k); }
    }

    // informative reads with their best allele, sample by sample (`bestAllelesBreakingTies()`)
    let mut informative: Vec<Informative> = Vec::new();
    for s in 0..data.read_likelihoods.number_of_samples() {
        let evidence = data.read_likelihoods.sample_evidence(s);
        let best: Vec<BestAllele> = data.read_likelihoods.best_alleles_breaking_ties_for_sample(s);
        for ba in &best {
            if !ba.is_informative() { continue; }
            let Some(a) = ba.allele_index else { continue };
            informative.push(Informative { allele: a, read: &data.reads[s][evidence[ba.evidence_index].idx as usize], likelihood: ba.likelihood });
        }
    }
    let all_reads = || (0..data.read_likelihoods.number_of_samples()).flat_map(|s| data.read_likelihoods.sample_evidence(s).iter().map(move |e| &data.reads[s][e.idx as usize]));
    let usable = |r: &Read| r.mapq != 0 && r.mapq != 255;

    // rank sum tests (RankSumTest.annotate; the AS_ classes run the same pooled test under Mutect2)
    let rank_sum = |element: &dyn Fn(&Informative) -> Option<f64>, read_pos: bool| -> Option<Value> {
        let (mut refs, mut alts) = (Vec::new(), Vec::new());
        for i in &informative {
            if !usable(i.read) { continue; }
            if read_pos && !(read_utils::get_soft_start(i.read) <= vc_end + 1 && read_utils::get_soft_end(i.read) >= vc_start) { continue; }
            let Some(v) = element(i) else { continue };
            if v == f64::NEG_INFINITY { continue; }
            if i.allele == 0 { refs.push(v) } else { alts.push(v) }
        }
        if refs.is_empty() && alts.is_empty() { return None; }
        let z = ann_stats::mann_whitney_z(&alts, &refs);
        if z.is_nan() { None } else { Some(Value::Str(format_fixed(z, 3))) }
    };
    let base_q = |i: &Informative| read_utils::get_read_base_quality_at_reference_coordinate(i.read, vc_start).map(|q| q as f64);
    let map_q = |i: &Informative| Some(i.read.mapq as f64);
    let read_pos = |i: &Informative| annotations::get_read_position(i.read, vc_start, vc_end);
    let mut put = |key: &str, v: Option<Value>| if let Some(v) = v { info.insert(key.to_string(), v); };
    if cfg.has(Ann::AS_BaseQualityRankSumTest) { put("AS_BaseQRankSum", rank_sum(&base_q, false)); }
    if cfg.has(Ann::BaseQualityRankSumTest) { put("BaseQRankSum", rank_sum(&base_q, false)); }
    if cfg.has(Ann::AS_MappingQualityRankSumTest) { put("AS_MQRankSum", rank_sum(&map_q, false)); }
    if cfg.has(Ann::MappingQualityRankSumTest) { put("MQRankSum", rank_sum(&map_q, false)); }
    if cfg.has(Ann::AS_ReadPosRankSumTest) { put("AS_ReadPosRankSum", rank_sum(&read_pos, true)); }
    if cfg.has(Ann::ReadPosRankSumTest) { put("ReadPosRankSum", rank_sum(&read_pos, true)); }
    if cfg.has(Ann::ClippingRankSumTest) { put("ClippingRankSum", rank_sum(&|i: &Informative| Some(hard_clipped_bases(i.read)), false)); }
    if cfg.has(Ann::LikelihoodRankSumTest) { put("LikelihoodRankSum", rank_sum(&|i: &Informative| Some(i.likelihood), false)); }

    // strand bias tests: the per-sample table is what StrandBiasBySample reports
    let table = |min_count: i32| -> [[i32; 2]; 2] {
        let mut t = [[0i32; 2]; 2];
        for g in &scratch.genotypes {
            if let Some(Value::Ints(sb)) = g.attributes.get("SB") {
                if sb.iter().sum::<i32>() > min_count { t[0][0] += sb[0]; t[0][1] += sb[1]; t[1][0] += sb[2]; t[1][1] += sb[3]; }
            }
        }
        t
    };
    let fs = |t: [[i32; 2]; 2]| Value::Str(format_fixed(ann_stats::fisher_strand_phred(ann_stats::fisher_strand_p_value(t)), 3));
    let sor = |t: [[i32; 2]; 2]| Value::Str(format_fixed(ann_stats::calculate_sor(t), 3));
    let sb_in_genotypes = cfg.has(Ann::StrandBiasBySample);
    if cfg.has(Ann::FisherStrand) { put("FS", Some(fs(table(2)))); }
    if cfg.has(Ann::StrandOddsRatio) { put("SOR", Some(sor(table(0)))); }
    // AS_StrandBiasTest.calculateAnnotationFromGTfield returns an empty map
    if cfg.has(Ann::AS_FisherStrand) && !sb_in_genotypes { put("AS_FS", Some(fs(table(2)))); }
    if cfg.has(Ann::AS_StrandOddsRatio) && !sb_in_genotypes { put("AS_SOR", Some(sor(table(2)))); }

    if cfg.has(Ann::RMSMappingQuality) && data.read_likelihoods.evidence_count() >= 1 {
        let (mut sq, mut n) = (0i64, 0i64);
        for r in all_reads() { if r.mapq != 255 { sq += (r.mapq as i64) * (r.mapq as i64); n += 1; } }
        put("MQ", Some(Value::Str(fmt2((sq as f64 / n as f64).sqrt()))));
    }
    if cfg.has(Ann::AS_RMSMappingQuality) {
        let mut sums: Vec<Option<f64>> = vec![None; n_alleles];
        for i in &informative { if i.read.mapq != 255 { *sums[i.allele].get_or_insert(0.0) += (i.read.mapq as i32 * i.read.mapq as i32) as f64; } }
        let mut s = String::new();
        for a in 1..n_alleles {
            if !s.is_empty() { s.push(','); }
            if let Some(sq) = sums[a] {
                let ad: i32 = rec.genotypes.iter().filter_map(|g| g.ad.as_ref()).map(|ad| ad[a]).sum();
                s.push_str(&fmt2((sq / ad as f64).sqrt()));
            }
        }
        put("AS_MQ", Some(Value::Str(s)));
    }
    if cfg.has(Ann::AssemblyComplexity) {
        let hap_bases: Vec<&[u8]> = x.hap_bases.iter().map(|b| b.as_slice()).collect();
        let reference_mode = cfg.args.assembly_complexity_reference_mode.then(|| x.ref_hap_index.expect("no reference haplotype"));
        let (hec, hapcomp, hapdom) = assembly_complexity(&rec.alleles, vc_start, x.event_maps, x.hap_support_counts, &hap_bases, reference_mode);
        put("HEC", Some(Value::Ints(hec)));
        put("HAPCOMP", Some(Value::Ints(hapcomp)));
        put("HAPDOM", Some(Value::Doubles(hapdom)));
    }
    if cfg.has(Ann::BaseQualityHistogram) {
        let mut values: Vec<BTreeMap<i32, i32>> = vec![BTreeMap::new(); n_alleles];
        for i in &informative { if usable(i.read) { if let Some(q) = annotations::get_base_quality(i.read, vc_start) { *values[i.allele].entry(q).or_insert(0) += 1; } } }
        let mut quals: Vec<i32> = values.iter().flat_map(|m| m.keys().copied()).collect();
        quals.sort();
        quals.dedup();
        let mut out = Vec::new();
        for q in quals { out.push(q); for &a in &order { out.push(values[a].get(&q).copied().unwrap_or(0)); } }
        put("BQHIST", Some(Value::Ints(out)));
    }
    if cfg.has(Ann::ChromosomeCounts) {
        // VariantContextUtils.calculateChromosomeCounts(vc, .., true, emptySet)
        let an: usize = rec.genotypes.iter().map(|g| g.alleles.len()).sum();
        if an > 0 {
            put("AN", Some(Value::Int(an as i64)));
            if n_alleles > 1 {
                let ac: Vec<i32> = (1..n_alleles).map(|a| rec.genotypes.iter().map(|g| g.alleles.iter().filter(|&&x| x == a).count() as i32).sum()).collect();
                let af: Vec<f64> = ac.iter().map(|&c| c as f64 / an as f64).collect();
                put("AC", Some(if ac.len() == 1 { Value::Int(ac[0] as i64) } else { Value::Ints(ac) }));
                put("AF", Some(if af.len() == 1 { Value::Double(af[0]) } else { Value::Doubles(af) }));
            }
        }
    }
    if cfg.has(Ann::CountNs) {
        let n = all_reads().filter(|r| read_utils::get_read_base_at_reference_coordinate(r, vc_start) == Some(b'N')).count();
        put("NCount", Some(Value::Int(n as i64)));
    }
    if cfg.has(Ann::GenotypeSummaries) { put("NCC", Some(Value::Int(0))); }
    if cfg.has(Ann::HaplotypeFilteringAnnotation) {
        put("ASSEMBLED_HAPS", Some(Value::Int(x.event_maps.len() as i64)));
        put("FILTERED_HAPS", Some(Value::Int(0)));
    }
    if cfg.has(Ann::MappingQualityZero) { put("MQ0", Some(Value::Str(all_reads().filter(|r| r.mapq == 0).count().to_string()))); }
    if cfg.has(Ann::OriginalAlignment) { put("OCM", Some(Value::Int(annotations::original_alignment(x.tumor_lods, data.read_likelihoods, data.reads)))); }
    if cfg.has(Ann::ReferenceBases) {
        let w = data.reference_context_window;
        let bases = &data.contig_reference[(w.start - 1) as usize..(w.end as usize).min(data.contig_reference.len())];
        let front = (vc_start - w.start - 10).max(0) as usize;
        let end = (front + 21).min(bases.len());
        let mut s = String::from_utf8_lossy(&bases[front.min(end)..end]).into_owned();
        while s.len() < 21 { s.push('N'); }
        put("REF_BASES", Some(Value::Str(s)));
    }
    if cfg.has(Ann::SampleList) {
        let names: Vec<&str> = rec.genotypes.iter().enumerate().filter(|(_, g)| g.alleles.iter().any(|&a| a != 0)).map(|(s, _)| x.sample_names[s].as_str()).collect();
        if !names.is_empty() { put("Samples", Some(Value::Str(names.join(",")))); }
    }
    if cfg.has(Ann::UniqueAltReadCount) {
        let counts: Vec<String> = (1..n_alleles).map(|a| {
            let mut set: Vec<(i64, i32)> = informative.iter().filter(|i| i.allele == a).map(|i| (read_utils::get_start(i.read), i.read.tlen)).collect();
            set.sort();
            set.dedup();
            set.len().to_string()
        }).collect();
        put("AS_UNIQ_ALT_READ_COUNT", Some(Value::Str(counts.join("|"))));
    }
    if cfg.enabled.iter().any(|a| a.is_flow()) { flow_annotations(rec, data, cfg, &mut info); }

    rec.info.extend(info);
}

/// Java `String.compareTo` on ASCII strings
fn java_string_cmp(a: &[u8], b: &[u8]) -> std::cmp::Ordering { a.cmp(b) }

/// `AssemblyComplexity.annotate(vc, haplotypeLikelihoods, germlineMode)`: (HEC, HAPCOMP, HAPDOM). `counts`: the
/// fragments best supported by each haplotype; `reference_mode`: the index of the reference haplotype with
/// `--assembly-complexity-reference-mode`, else the germline haplotypes are the one or two best supported ones.
pub(crate) fn assembly_complexity(alleles: &[VAllele], vc_start: i64, event_maps: &[m2_core::haplotype::EventMap], counts: &[i32], hap_bases: &[&[u8]], reference_mode: Option<usize>) -> (Vec<i32>, Vec<i32>, Vec<f64>) {
    let n_haps = event_maps.len();
    // haplotypes grouped by their events away from this locus
    let mut groups: HashMap<String, i32> = HashMap::new();
    for h in 0..n_haps {
        let key: String = event_maps[h].get_events().filter(|e| e.start != vc_start).map(|e| format!("{}{}", e.start, String::from_utf8_lossy(&e.alt_allele))).collect();
        *groups.entry(key).or_insert(0) += counts[h];
    }
    let mut hec: Vec<i32> = groups.into_values().collect();
    hec.sort_by(|a, b| b.cmp(a));
    let mut by_support: Vec<usize> = (0..n_haps).collect();
    by_support.sort_by(|&a, &b| counts[b].cmp(&counts[a]).then_with(|| java_string_cmp(hap_bases[a], hap_bases[b])));
    let germline: Vec<usize> = match reference_mode {
        Some(r) => vec![r],
        None => {
            let mut g = vec![by_support[0]];
            if n_haps > 1 && counts[by_support[1]] >= counts[by_support[0]] / 2 { g.push(by_support[1]); }
            g
        }
    };
    let contains_alt = |h: usize, alt: &VAllele| -> bool {
        let ov = event_maps[h].get_overlapping_events(vc_start);
        let Some(e) = ov.first() else { return false };
        if e.start != vc_start { return false; }
        let excess = alleles[0].len() as i64 - e.ref_allele.len() as i64;
        if e.alt_allele.len() as i64 + excess != alt.bases.len() as i64 || e.alt_allele.len() > alt.bases.len() { return false; }
        e.alt_allele[..] == alt.bases[..e.alt_allele.len()]
    };
    let unique = |h1: usize, h2: usize| event_maps[h1].get_events().filter(|e| e.start != vc_start).filter(|e| event_maps[h2].map.get(&e.start) != Some(*e)).count() as i32;
    let special = |a: &VAllele| a.is_symbolic() || a.bases.first() == Some(&b'*');
    let mut hapcomp = Vec::new();
    let mut hapdom = Vec::new();
    for alt in &alleles[1..] {
        if special(alt) { hapcomp.push(0); hapdom.push(0.0); continue; }
        let with: Vec<usize> = by_support.iter().copied().filter(|&h| contains_alt(h, alt)).collect();
        hapcomp.push(match with.first() { Some(&m) => germline.iter().map(|&g| unique(g, m) + unique(m, g)).min().unwrap(), None => 0 });
        let c: Vec<i32> = with.iter().map(|&h| counts[h]).collect();
        let max = c.iter().copied().max().unwrap_or(0);
        hapdom.push(if max == 0 { 1.0 / n_haps as f64 } else { max as f64 / c.iter().sum::<i32>() as f64 });
    }
    (hec, hapcomp, hapdom)
}

/// `FlowBasedKeyCodec.baseArrayToKey(bases, flowOrder)`; `None` where Java throws (a base outside the flow order)
fn base_array_to_key(bases: &[u8], flow_order: &[u8]) -> Option<Vec<i32>> {
    let mut result = Vec::new();
    let (mut loc, mut flow_number, mut guard) = (0usize, 0usize, 0usize);
    let period = flow_order.len();
    while loc < bases.len() {
        let flow_base = flow_order[flow_number % period];
        if bases[loc] != flow_base && bases[loc] != b'N' {
            result.push(0);
            guard += 1;
            if guard > period { return None; }
        } else {
            let mut count = 0;
            while loc < bases.len() && (bases[loc] == flow_base || bases[loc] == b'N') { loc += 1; count += 1; }
            result.push(count);
            guard = 0;
        }
        flow_number += 1;
    }
    Some(result)
}

/// The `FlowAnnotatorBase` annotations that do not need a flow order (GcContent, HmerIndelLength, HmerIndelNuc,
/// HmerMotifs, IndelClassify, IndelLength, VariantType). CycleSkipStatus needs `--flow-order-for-annotations` and
/// emits nothing without it.
fn flow_annotations(rec: &VariantRecord, data: &AnnotationData, cfg: &AnnotationConfig, info: &mut BTreeMap<String, Value>) {
    const MOTIF_SIZE: i64 = 5;
    // establishFlowOrder: the first `--flow-order-for-annotations` element without a read group (the read-group
    // lookup of Java discards its result), else FlowBasedRead.DEFAULT_FLOW_ORDER
    let given_flow_order: Option<&[u8]> = cfg.args.flow_order.iter().find(|e| e.split(':').count() == 1).map(|e| e.as_bytes());
    #[allow(non_snake_case)]
    let FLOW_ORDER: &[u8] = given_flow_order.unwrap_or(b"TGCA");
    let w = data.reference_context_window;
    let win_end = w.end.min(data.contig_reference.len() as i64);
    // ref.getBases() over ref.getWindow()
    let base_at = |pos: i64| -> Option<u8> { if pos >= w.start && pos <= win_end { Some(data.contig_reference[(pos - 1) as usize]) } else { None } };
    let motif = |start: i64, len: i64| -> Option<Vec<u8>> { if start >= w.start && start + len - 1 <= win_end { Some(data.contig_reference[(start - 1) as usize..(start - 1 + len) as usize].to_vec()) } else { None } };
    let reference = &rec.alleles[0];
    let ref_len = reference.len();
    let alts = &rec.alleles[1..];
    let special = |a: &VAllele| a.is_span_del() || a.is_non_ref();
    let list = |v: Vec<Option<String>>| Value::Str(if v.is_empty() { ".".to_string() } else { v.into_iter().map(|x| x.unwrap_or_else(|| ".".to_string())).collect::<Vec<_>>().join(",") });

    // indelClassify
    let indel: Vec<&str> = alts.iter().map(|a| if ref_len == a.len() { "NA" } else if ref_len < a.len() { "ins" } else { "del" }).collect();
    let indel_length: Vec<Option<String>> = alts.iter().map(|a| if !special(a) && a.len() != ref_len { Some((ref_len as i64 - a.len() as i64).abs().to_string()) } else { None }).collect();
    if cfg.has(Ann::IndelClassify) { info.insert("X_IC".to_string(), list(indel.iter().map(|s| Some(s.to_string())).collect())); }
    if cfg.has(Ann::IndelLength) { info.insert("X_IL".to_string(), list(indel_length)); }

    // isHmerIndel
    let mut hmer_len: Vec<i32> = Vec::new();
    let mut hmer_nuc: Vec<Option<String>> = Vec::new();
    let mut right_motif: Vec<Option<String>> = Vec::new();
    let mut hmer_ok = true;
    for a in alts {
        hmer_len.push(0);
        hmer_nuc.push(None);
        right_motif.push(None);
        if special(a) { continue; }
        let Some(before) = base_at(rec.start - 1) else { hmer_ok = false; break };
        // getReferenceHmerPlus(vc.getEnd() + 1, MOTIF_SIZE)
        let mut pos = rec.end + 1;
        let Some(base0) = base_at(pos) else { hmer_ok = false; break };
        let mut after = vec![base0];
        pos += 1;
        while let Some(b) = base_at(pos) { if b != base0 { break; } after.push(b); pos += 1; }
        for _ in 0..MOTIF_SIZE { match base_at(pos) { Some(b) => { after.push(b); pos += 1; } None => break } }
        let build = |bases: &[u8]| { let mut h = vec![before]; h.extend_from_slice(bases); h.extend_from_slice(&after); h };
        let (ref_hap, alt_hap) = (build(&reference.bases), build(&a.bases));
        let (Some(ref_key), Some(alt_key)) = (base_array_to_key(&ref_hap, FLOW_ORDER), base_array_to_key(&alt_hap, FLOW_ORDER)) else { continue };
        if ref_key.len() != alt_key.len() { continue; }
        let mut diff: Option<usize> = None;
        let mut ref_bases_up_incl_hmer = 0usize;
        let mut two = false;
        for n in 0..ref_key.len() {
            if diff.is_none() { ref_bases_up_incl_hmer += ref_key[n] as usize; }
            if ref_key[n] != alt_key[n] { if diff.is_some() { two = true; break; } else { diff = Some(n); } }
        }
        let Some(d) = diff else { continue };
        if two { continue; }
        let length = ref_key[d].max(alt_key[d]);
        if length == 0 { continue; }
        *hmer_len.last_mut().unwrap() = length;
        *hmer_nuc.last_mut().unwrap() = Some((FLOW_ORDER[d % FLOW_ORDER.len()] as char).to_string());
        if a.len() != ref_len {
            let m = &ref_hap[ref_bases_up_incl_hmer.min(ref_hap.len())..ref_hap.len().min(ref_bases_up_incl_hmer + MOTIF_SIZE as usize)];
            *right_motif.last_mut().unwrap() = Some(String::from_utf8_lossy(m).into_owned());
        }
    }
    if hmer_ok {
        if cfg.has(Ann::HmerIndelLength) { info.insert("X_HIL".to_string(), Value::Ints(hmer_len.clone())); }
        if cfg.has(Ann::HmerIndelNuc) { info.insert("X_HIN".to_string(), list(hmer_nuc)); }
    }
    // getLeftMotif
    let left_motif: Option<Vec<String>> = motif(rec.start - MOTIF_SIZE, MOTIF_SIZE).map(|m| alts.iter().map(|a| {
        let mut s = String::from_utf8_lossy(&m).into_owned();
        if a.len() != ref_len { s = format!("{}{}", &s[1..], reference.bases[0] as char); }
        s
    }).collect());
    // getRightMotif
    let right_motif: Option<Vec<String>> = if hmer_ok {
        motif(rec.start + ref_len as i64, MOTIF_SIZE).map(|m| { let m = String::from_utf8_lossy(&m).into_owned(); right_motif.iter().map(|r| r.clone().unwrap_or_else(|| m.clone())).collect() })
    } else { None };
    if cfg.has(Ann::HmerMotifs) {
        if let Some(l) = &left_motif { info.insert("X_LM".to_string(), list(l.iter().cloned().map(Some).collect())); }
        if let Some(r) = &right_motif { info.insert("X_RM".to_string(), list(r.iter().cloned().map(Some).collect())); }
    }
    // cycleSkip (CycleSkipStatus is only calculated with a flow order from the command line)
    if cfg.has(Ann::CycleSkipStatus) && given_flow_order.is_some() {
        if let (Some(left), Some(right)) = (&left_motif, &right_motif) {
            let mut css: Vec<Option<String>> = Vec::new();
            let mut ok = true;
            for (i, a) in alts.iter().enumerate() {
                if special(a) || a.len() != ref_len { css.push(Some("NA".to_string())); continue; }
                let hap = |allele: &[u8]| { let mut h = left[i].as_bytes().to_vec(); h.extend_from_slice(allele); h.extend_from_slice(right[i].as_bytes()); h };
                let (Some(ref_key), Some(alt_key)) = (base_array_to_key(&hap(&reference.bases), FLOW_ORDER), base_array_to_key(&hap(&a.bases), FLOW_ORDER)) else { ok = false; break };
                let v = if ref_key.len() != alt_key.len() { "cycle-skip" } else if ref_key.iter().zip(&alt_key).any(|(r, a)| (*r == 0) != (*a == 0)) { "possible-cycle-skip" } else { "non-skip" };
                css.push(Some(v.to_string()));
            }
            if ok { info.insert("X_CSS".to_string(), list(css)); }
        }
    }
    if cfg.has(Ann::GcContent) {
        if let Some(seq) = motif(rec.start - 5 + 1, 10) {
            let gc = seq.iter().filter(|&&b| b == b'G' || b == b'C').count();
            info.insert("X_GCC".to_string(), Value::Str(java_float(gc as f32 / seq.len() as f32)));
        }
    }
    if cfg.has(Ann::VariantType) {
        let is_snp = alts.iter().zip(&indel).all(|(a, i)| special(a) || *i == "NA");
        let v = if is_snp { "snp" } else if hmer_ok && alts.iter().zip(&hmer_len).all(|(a, &l)| special(a) || l != 0) { "h-indel" } else { "non-h-indel" };
        info.insert("VARIANT_TYPE".to_string(), Value::Str(v.to_string()));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decimal_formats() {
        assert_eq!(decimal_format(3.56, 2), "3.56");
        assert_eq!(decimal_format(420.3, 2), "420.3");
        assert_eq!(decimal_format(31.0, 2), "31");
        assert_eq!(decimal_format(0.0, 2), "0");
        assert_eq!(decimal_format(-1e-9, 2), "-0");
        assert_eq!(decimal_format(0.1367, 4), "0.1367");
        assert_eq!(decimal_format(f64::NAN, 4), "NaN");
        assert_eq!(java_float(0.3), "0.3");
        assert_eq!(java_float(1.0), "1.0");
        assert_eq!(base_array_to_key(b"TTGCA", b"TGCA"), Some(vec![2, 1, 1, 1]));
        assert_eq!(base_array_to_key(b"AT", b"TGCA"), Some(vec![0, 0, 0, 1, 1]));
    }
}

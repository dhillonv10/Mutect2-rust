//! `tools/walkers/readorientation`: `ArtifactState`, `ArtifactPrior`, `ArtifactPriorCollection`,
//! `F1R2FilterConstants` and `LearnReadOrientationModelEngine.computeResponsibilities` (shared by the
//! read-orientation filter and the prior learner).

use crate::cmath::beta_binomial_log_probability;
use crate::jmath;
use crate::tables::Table;
use crate::vcf::Res;

/// Number of `ArtifactState` values. Ordinals: F1R2_{A,C,G,T} = 0..3, F2R1_{A,C,G,T} = 4..7,
/// HOM_REF = 8, GERMLINE_HET = 9, SOMATIC_HET = 10, HOM_VAR = 11.
pub const NUM_STATES: usize = 12;
pub const HOM_REF: usize = 8;
pub const GERMLINE_HET: usize = 9;
pub const SOMATIC_HET: usize = 10;
pub const HOM_VAR: usize = 11;
pub const STATE_NAMES: [&str; NUM_STATES] = ["F1R2_A", "F1R2_C", "F1R2_G", "F1R2_T", "F2R1_A", "F2R1_C", "F2R1_G", "F2R1_T", "HOM_REF", "GERMLINE_HET", "SOMATIC_HET", "HOM_VAR"];
/// column names of the artifact-prior table, in `ArtifactPriorTableColumn` order
pub const PRIOR_COLUMNS: [&str; 16] = ["context", "rev_comp", "f1r2_a", "f1r2_c", "f1r2_g", "f1r2_t", "f2r1_a", "f2r1_c", "f2r1_g", "f2r1_t", "hom_ref", "germline_het", "somatic_het", "hom_var", "num_examples", "num_alt_examples"];

/// Index 0..3 of a base in `Nucleotide.STANDARD_BASES` order (A, C, G, T).
pub fn base_index(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// `ArtifactState.getRevCompState().ordinal()`
pub fn rev_comp_state(s: usize) -> usize {
    match s {
        0..=3 => 4 + (3 - s),
        4..=7 => 3 - (s - 4),
        _ => s,
    }
}

/// `SequenceUtil.reverseComplement` for an ACGT k-mer
pub fn reverse_complement(kmer: &str) -> String {
    kmer.bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            b'T' => 'A',
            o => o as char,
        })
        .collect()
}

/// `F1R2FilterConstants.ALL_KMERS` (htsjdk `SequenceUtil.generateAllKmers(3)` order: breadth-first
/// expansion, with the first completed k-mer, AAA, re-queued at the very end).
pub fn all_kmers() -> Vec<String> {
    let bases = ['A', 'C', 'G', 'T'];
    let mut v = Vec::with_capacity(64);
    for a in bases {
        for b in bases {
            for c in bases {
                v.push(format!("{a}{b}{c}"));
            }
        }
    }
    let first = v.remove(0);
    v.push(first);
    v
}

/// `F1R2FilterConstants.CANONICAL_KMERS`: for each k-mer / reverse-complement pair the lexicographically
/// smaller one, in order of first appearance in `ALL_KMERS`.
pub fn canonical_kmers() -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for k in all_kmers() {
        let rc = reverse_complement(&k);
        let canon = if k <= rc { k } else { rc };
        if !out.contains(&canon) {
            out.push(canon);
        }
    }
    out
}

/// `LearnReadOrientationModelEngine.getFlatPrior(refAllele)`
pub fn flat_prior(ref_base_index: usize) -> [f64; NUM_STATES] {
    let mut prior = [1.0 / (NUM_STATES - 2) as f64; NUM_STATES];
    prior[ref_base_index] = 0.0;
    prior[4 + ref_base_index] = 0.0;
    prior
}

/// `ArtifactPrior`
#[derive(Clone, Debug)]
pub struct ArtifactPrior {
    pub reference_context: String,
    pub pi: [f64; NUM_STATES],
    pub num_examples: i32,
    pub num_alt_examples: i32,
}

impl ArtifactPrior {
    /// `getReverseComplement()`
    pub fn reverse_complement(&self) -> ArtifactPrior {
        let mut pi = [0.0; NUM_STATES];
        for s in 0..NUM_STATES {
            pi[s] = self.pi[rev_comp_state(s)];
        }
        ArtifactPrior { reference_context: reverse_complement(&self.reference_context), pi, num_examples: self.num_examples, num_alt_examples: self.num_alt_examples }
    }
}

/// `ArtifactPriorCollection`: one prior per 3-mer, kept in `ALL_KMERS` insertion order.
#[derive(Clone, Debug)]
pub struct ArtifactPriorCollection {
    pub sample: String,
    priors: Vec<ArtifactPrior>,
}

impl ArtifactPriorCollection {
    pub fn new(sample: &str) -> Self {
        let priors = all_kmers()
            .into_iter()
            .map(|k| {
                let pi = flat_prior(base_index(k.as_bytes()[1]).unwrap());
                ArtifactPrior { reference_context: k, pi, num_examples: 0, num_alt_examples: 0 }
            })
            .collect();
        ArtifactPriorCollection { sample: sample.to_string(), priors }
    }

    pub fn get(&self, ref_context: &str) -> Option<&ArtifactPrior> {
        self.priors.iter().find(|p| p.reference_context == ref_context)
    }

    /// `set(artifactPrior)`: stores the prior and its reverse complement (canonical contexts only)
    pub fn set(&mut self, prior: ArtifactPrior) -> Res<()> {
        let rc = prior.reverse_complement();
        let i = self.priors.iter().position(|p| p.reference_context == prior.reference_context).ok_or_else(|| format!("invalid reference context {}", prior.reference_context))?;
        if self.priors[i].num_examples != 0 {
            return Err(format!("updating an existing ArtifactPrior is not allowed. Ref context = {}", prior.reference_context).into());
        }
        if prior.reference_context > rc.reference_context {
            return Err("set must be called on an artifactPrior object with a canonical representation".into());
        }
        self.priors[i] = prior;
        let j = self.priors.iter().position(|p| p.reference_context == rc.reference_context).unwrap();
        self.priors[j] = rc;
        Ok(())
    }

    /// `readArtifactPriors(file)` from the table text
    pub fn parse(text: &str, source: &str) -> Res<ArtifactPriorCollection> {
        let t = Table::parse(text, source)?;
        let sample = t.metadata.get("SAMPLE").cloned().ok_or_else(|| format!("{source}: artifact prior table without SAMPLE metadata"))?;
        let ctx_col = t.col("context")?;
        let state_cols: Vec<usize> = PRIOR_COLUMNS[2..14].iter().map(|c| t.col(c)).collect::<Res<_>>()?;
        let (n_col, nalt_col) = (t.col("num_examples")?, t.col("num_alt_examples")?);
        let mut coll = ArtifactPriorCollection::new(&sample);
        for canon in canonical_kmers() {
            let r = (0..t.rows.len()).find(|&r| t.rows[r][ctx_col] == canon).ok_or_else(|| format!("ArtifactPrior object isn't present for reference context {canon} in file {source}"))?;
            let mut pi = [0.0; NUM_STATES];
            for (s, &c) in state_cols.iter().enumerate() {
                pi[s] = t.double(r, c)?;
            }
            coll.set(ArtifactPrior { reference_context: canon, pi, num_examples: t.int(r, n_col)? as i32, num_alt_examples: t.int(r, nalt_col)? as i32 })?;
        }
        Ok(coll)
    }

    /// `writeArtifactPriors`: the table text. Rows follow the iteration order of Java's
    /// `HashMap<String, ArtifactPrior>` (initial capacity 64, resized to 128 buckets by the 49th insertion).
    pub fn to_table_text(&self) -> String {
        let mut s = format!("#<METADATA>SAMPLE={}\n{}\n", self.sample, PRIOR_COLUMNS.join("\t"));
        let mut order: Vec<usize> = (0..self.priors.len()).collect();
        let bucket = |k: &str| {
            let mut h: u32 = 0;
            for b in k.bytes() {
                h = h.wrapping_mul(31).wrapping_add(b as u32);
            }
            ((h ^ (h >> 16)) & 127) as usize
        };
        order.sort_by_key(|&i| bucket(&self.priors[i].reference_context));
        for i in order {
            let p = &self.priors[i];
            s.push_str(&p.reference_context);
            s.push('\t');
            s.push_str(&reverse_complement(&p.reference_context));
            for v in p.pi {
                s.push('\t');
                s.push_str(&jmath::double_to_string(v));
            }
            s.push_str(&format!("\t{}\t{}\n", p.num_examples, p.num_alt_examples));
        }
        s
    }
}

// allele fraction pseudocounts (alpha, beta) per state: getPseudoCountsForAlleleFraction()
fn allele_fraction_pseudo_counts(state: usize) -> (f64, f64) {
    match state {
        0..=7 => (1.0, 9.0),
        HOM_REF => (3.0, 10000.0),
        GERMLINE_HET => (5.0, 5.0),
        SOMATIC_HET => (2.0, 5.0),
        _ => (10000.0, 3.0),
    }
}

// getPseudoCountsForAltF1R2Fraction()
fn alt_f1r2_fraction_pseudo_counts(state: usize) -> (f64, f64) {
    match state {
        0..=3 => (100.0, 1.0),
        4..=7 => (1.0, 100.0),
        _ => (10.0, 10.0),
    }
}

/// `LearnReadOrientationModelEngine.computeResponsibilities(refAllele, altAllele, altDepth, f1r2AltCount,
/// depth, artifactPrior, givenNotHomRef)`; alleles are base indices (A, C, G, T = 0..3).
pub fn compute_responsibilities(ref_allele: usize, alt_allele: usize, alt_depth: i32, f1r2_alt_count: i32, depth: i32, artifact_prior: &[f64; NUM_STATES], given_not_hom_ref: bool) -> Vec<f64> {
    let mut log_unnormalized = [0.0f64; NUM_STATES];
    for state in 0..NUM_STATES {
        // ref-to-ref "artifacts" are really hom ref
        if state < 8 && state % 4 == ref_allele {
            log_unnormalized[state] = f64::NEG_INFINITY;
            continue;
        }
        if state < 8 && state % 4 != alt_allele {
            log_unnormalized[state] = f64::NEG_INFINITY;
            continue;
        }
        let (afa, afb) = allele_fraction_pseudo_counts(state);
        let (fa, fb) = alt_f1r2_fraction_pseudo_counts(state);
        // computeLogPosterior
        log_unnormalized[state] = jmath::log(artifact_prior[state]) + beta_binomial_log_probability(afa, afb, depth, alt_depth) + beta_binomial_log_probability(fa, fb, alt_depth, f1r2_alt_count);
    }
    if given_not_hom_ref {
        log_unnormalized[HOM_REF] = f64::NEG_INFINITY;
    }
    jmath::normalize_from_log_to_linear_space(&log_unnormalized)
}

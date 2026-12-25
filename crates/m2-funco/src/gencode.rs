//! `GencodeFuncotationFactory` with the parts of `FuncotatorUtils`, `ProteinChangeInfo`, `SequenceComparison`
//! and `TranscriptSelectionMode` it uses. Functions keep the names of the Java methods they port.

use crate::aa;
use crate::fasta::Fasta;
use crate::funcotation::{Funcotation, GencodeFuncotation, Vc, GENCODE_FIELDS};
use crate::gtf::{Exon, Gene, Gtf, Iv, Transcript};
use crate::variant::{allele_len, base_string, is_symbolic, revcomp, Var, VcType, SPAN_DEL};
use crate::{sub, sub_from, FErr, FRes};
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};

const GC_CONTENT_WINDOW: i64 = 200;
const REFERENCE_WINDOW: i64 = 10;
const NUM_LEADING_BASES_FOR_UTR: i64 = 2;
const TRANSCRIPT_END_WINDOW_PADDING_THRESHOLD: i64 = 10;
pub const NO_TRANSCRIPT: &str = "no_transcript";

const APPRIS: [&str; 14] = [
    "appris_principal",
    "appris_principal_1",
    "appris_principal_2",
    "appris_principal_3",
    "appris_principal_4",
    "appris_principal_5",
    "appris_alternative_1",
    "appris_alternative_2",
    "appris_candidate_highest_score",
    "appris_candidate_longest_ccds",
    "appris_candidate_ccds",
    "appris_candidate_longest_seq",
    "appris_candidate_longest",
    "appris_candidate",
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    BestEffect,
    Canonical,
    All,
}

impl Mode {
    pub fn name(self) -> &'static str {
        match self {
            Mode::BestEffect => "BEST_EFFECT",
            Mode::Canonical => "CANONICAL",
            Mode::All => "ALL",
        }
    }
    pub fn parse(s: &str) -> Option<Mode> {
        match s {
            "BEST_EFFECT" => Some(Mode::BestEffect),
            "CANONICAL" => Some(Mode::Canonical),
            "ALL" => Some(Mode::All),
            _ => None,
        }
    }
}

/// The reference around one variant: `ReferenceContext` with the variant as interval and no window.
pub struct RefCtx<'a> {
    pub fasta: &'a mut Fasta,
    pub contig: &'a str,
    pub start: i64,
    pub end: i64,
}

impl RefCtx<'_> {
    /// `ReferenceContext.getBases(SimpleInterval)`
    fn bases(&mut self, start: i64, end: i64) -> FRes<String> {
        if start > end {
            return Err(FErr::Fatal(format!("java.lang.IllegalArgumentException: Invalid interval. Contig:{} start:{start} end:{end}", self.contig)));
        }
        Ok(String::from_utf8(self.fasta.fetch(self.contig, start, end)?).unwrap())
    }

    /// `ReferenceContext.getBases(leading, trailing)`: the window is trimmed to the contig.
    fn window(&mut self, leading: i64, trailing: i64) -> FRes<Vec<u8>> {
        let len = self.fasta.length(self.contig).ok_or_else(|| FErr::Fatal(format!("A USER ERROR has occurred: Contig {} not present in the reference", self.contig)))?;
        self.fasta.fetch(self.contig, (self.start - leading).max(1), (self.end + trailing).min(len))
    }
}

struct TxInfo {
    map_key: String,
    cds_start: i64,
    cds_end: i64,
    has_5p_utr: bool,
    utr5_start: i64,
    utr5_end: i64,
}

pub struct GencodeFactory {
    pub name: String,
    pub version: String,
    pub ncbi_build: Option<String>,
    pub mode: Mode,
    /// `--transcript-list`, as given
    pub user_transcripts: HashSet<String>,
    pub five_prime_flank: i64,
    pub three_prime_flank: i64,
    pub splice_site_window: i64,
    pub prefer_mane: bool,
    pub is_b37: bool,
    /// severity of each classification (`--custom-variant-classification-order` changes it)
    pub severity: HashMap<Vc, i32>,
    pub overrides: Vec<(String, String)>,
    gtf: Gtf,
    tx_fasta: Fasta,
    tx_map: HashMap<String, TxInfo>,
}

fn num_after(field: &str, prefix_len: usize) -> Option<(i64, i64)> {
    let rest = &field[prefix_len..];
    let (a, b) = rest.split_once('-')?;
    let b: String = b.chars().take_while(|c| c.is_ascii_digit()).collect();
    Some((a.parse().ok()?, b.parse().ok()?))
}

/// `FuncotatorUtils.getTranscriptIdWithoutVersionNumber`
pub fn tx_id_without_version(id: &str) -> &str {
    match id.rfind('.') {
        Some(i) if i + 1 < id.len() && id[i + 1..].bytes().all(|b| b.is_ascii_digit()) => &id[..i],
        _ => id,
    }
}

fn strand_corrected(allele: &str, negative: bool) -> String {
    if negative {
        revcomp(allele)
    } else {
        allele.to_string()
    }
}

fn is_frameshift(ref_len: i64, alt_len: i64) -> bool {
    (ref_len - alt_len).abs() % 3 != 0
}

/// `SequenceComparison`
#[derive(Default)]
struct SeqComp {
    negative: bool,
    reference_bases: String,
    gc_content: f64,
    reference_allele: String,
    allele_start: i64,
    transcript_allele_start: i64,
    coding_sequence_allele_start: i64,
    exon_start: i64,
    exon_end: i64,
    aligned_coding_sequence_allele_start: i64,
    aligned_reference_allele_stop: i64,
    aligned_reference_allele: String,
    alternate_allele: String,
    aligned_alternate_allele: String,
    transcript_coding_sequence: Option<String>,
    aligned_coding_sequence_reference_allele: String,
    aligned_coding_sequence_alternate_allele: String,
    protein: Option<ProteinChangeInfo>,
}

#[derive(Debug, Default, PartialEq)]
struct ProteinChangeInfo {
    aa_start_pos: i64,
    aa_end_pos: i64,
    ref_aa_seq: String,
    alt_aa_seq: String,
}

fn ceil_div3(x: i64) -> i64 {
    (x as f64 / 3.0).ceil() as i64
}

/// `FuncotatorUtils.isIndelBetweenCodons`
fn is_indel_between_codons(cs_start: i64, aligned_start: i64, ref_allele: &str, negative: bool) -> bool {
    if !negative {
        ((cs_start - aligned_start) + ref_allele.len() as i64) % 3 == 0
    } else {
        cs_start == aligned_start
    }
}

impl ProteinChangeInfo {
    fn create(ref_allele: &str, alt_allele: &str, cs_start: i64, aligned_start: i64, coding: &str, negative: bool, mito: bool) -> FRes<ProteinChangeInfo> {
        let (rl, al) = (ref_allele.len() as i64, alt_allele.len() as i64);
        let frameshift = is_frameshift(rl, al);
        let alt_coding = format!("{}{}{}", sub(coding, 0, cs_start - 1)?, alt_allele, sub_from(coding, cs_start + rl - 1)?);
        let ref_prot = aa::protein(coding, mito);
        let alt_prot = aa::protein(&alt_coding, mito);
        let (rb, ab) = (ref_prot.as_bytes(), alt_prot.as_bytes());
        let mut start_index = (aligned_start - 1) / 3;
        for i in 0..rb.len().max(ab.len()) {
            if i >= rb.len() || i >= ab.len() || rb[i] != ab[i] {
                start_index = i as i64;
                break;
            }
        }
        let between = is_indel_between_codons(cs_start, aligned_start, ref_allele, negative);
        let num_alt = ceil_div3(al - 1);
        let num_ref = ceil_div3(rl - 1);
        let mut p = ProteinChangeInfo::default();
        if frameshift {
            // initializeForFrameshift
            p.aa_start_pos = start_index + 1;
            p.aa_end_pos = p.aa_start_pos;
            if p.aa_end_pos > ref_prot.len() as i64 {
                p.ref_aa_seq = sub(&ref_prot, ref_prot.len() as i64 - 1, ref_prot.len() as i64)?.to_string();
            } else {
                p.ref_aa_seq = sub(&ref_prot, start_index, p.aa_end_pos)?.to_string();
            }
        } else if rl < al {
            // initializeForInsertion
            if between {
                p.aa_start_pos = (aligned_start - 1) / 3 + if negative { 0 } else { 1 };
                p.aa_end_pos = p.aa_start_pos + 1;
                let end = (start_index + num_alt).min(alt_prot.len() as i64);
                p.alt_aa_seq = sub(&alt_prot, start_index, end)?.to_string();
            } else {
                let start_index = (aligned_start - 1) / 3;
                p.aa_start_pos = start_index + 1;
                p.aa_end_pos = p.aa_start_pos + num_ref;
                p.ref_aa_seq = sub(&ref_prot, start_index, p.aa_end_pos)?.to_string();
                let end = (p.aa_start_pos + num_alt).min(alt_prot.len() as i64);
                p.alt_aa_seq = sub(&alt_prot, start_index, end)?.to_string();
                p.trim_insertion()?;
            }
        } else if rl > al {
            // initializeForDeletion
            if between {
                let start_index = (aligned_start - 1) / 3 + if negative { 0 } else { 1 };
                p.aa_start_pos = start_index + 1;
                p.aa_end_pos = p.aa_start_pos + num_ref - 1;
                let end = (start_index + num_ref).min(ref_prot.len() as i64);
                p.ref_aa_seq = sub(&ref_prot, start_index, end)?.to_string();
            } else {
                let start_index = (aligned_start - 1) / 3;
                let end_offset = if negative { 0 } else { 1 };
                p.aa_start_pos = start_index + 1;
                p.aa_end_pos = p.aa_start_pos + num_ref + end_offset;
                let ref_end = p.aa_end_pos.min(ref_prot.len() as i64);
                p.ref_aa_seq = sub(&ref_prot, start_index, ref_end)?.to_string();
                let alt_end = (p.aa_start_pos + num_alt + end_offset).min(alt_prot.len() as i64);
                p.alt_aa_seq = sub(&alt_prot, start_index, alt_end)?.to_string();
                p.trim_deletion()?;
            }
            if p.alt_aa_seq.is_empty() {
                p.aa_end_pos = p.aa_start_pos;
            }
        } else {
            // initializeForOnp
            let mut i = start_index;
            while (i as usize) < rb.len() && (i as usize) < ab.len() && rb[i as usize] != ab[i as usize] {
                i += 1;
            }
            let end_index = i;
            if start_index == end_index {
                p.aa_start_pos = start_index + 1;
                p.aa_end_pos = p.aa_start_pos;
                p.ref_aa_seq = sub(&ref_prot, start_index, start_index + 1)?.to_string();
                p.alt_aa_seq = p.ref_aa_seq.clone();
            } else {
                p.aa_start_pos = start_index + 1;
                p.aa_end_pos = end_index;
                p.ref_aa_seq = sub(&ref_prot, start_index, end_index)?.to_string();
                p.alt_aa_seq = sub(&alt_prot, start_index, end_index)?.to_string();
            }
        }
        Ok(p)
    }

    fn front_must_be_trimmed(&self) -> bool {
        !self.ref_aa_seq.is_empty() && !self.alt_aa_seq.is_empty() && self.ref_aa_seq.as_bytes()[0] == self.alt_aa_seq.as_bytes()[0]
    }

    fn last_ref(&self) -> FRes<u8> {
        self.ref_aa_seq.as_bytes().last().copied().ok_or_else(|| FErr::Fatal("java.lang.StringIndexOutOfBoundsException: index -1, length 0".to_string()))
    }

    fn trim_deletion(&mut self) -> FRes<()> {
        let mut front = self.front_must_be_trimmed();
        let mut back = true;
        while front || back {
            if front {
                self.aa_start_pos += 1;
                self.aa_end_pos = self.aa_start_pos;
                self.ref_aa_seq.remove(0);
                self.alt_aa_seq.remove(0);
            }
            back = !self.alt_aa_seq.is_empty() && self.last_ref()? == *self.alt_aa_seq.as_bytes().last().unwrap();
            if back {
                self.aa_end_pos -= 1;
                self.ref_aa_seq.pop();
                self.alt_aa_seq.pop();
            }
            front = self.front_must_be_trimmed();
        }
        Ok(())
    }

    fn trim_insertion(&mut self) -> FRes<()> {
        let mut front = self.front_must_be_trimmed();
        let mut back = true;
        while front || back {
            if front {
                self.aa_end_pos += 1;
                self.ref_aa_seq.remove(0);
                self.alt_aa_seq.remove(0);
            }
            back = !self.ref_aa_seq.is_empty() && {
                let a = self.alt_aa_seq.as_bytes().last().copied().ok_or_else(|| FErr::Fatal("java.lang.StringIndexOutOfBoundsException: index -1, length 0".to_string()))?;
                self.last_ref()? == a
            };
            if back {
                if self.aa_start_pos == self.aa_end_pos {
                    self.aa_start_pos -= 1;
                } else {
                    self.aa_end_pos -= 1;
                }
                self.ref_aa_seq.pop();
                self.alt_aa_seq.pop();
            }
            front = self.front_must_be_trimmed();
        }
        Ok(())
    }
}

// ------------------------------------------------------------------------------------------------------------
// FuncotatorUtils
// ------------------------------------------------------------------------------------------------------------

/// `FuncotatorUtils.getStartPositionInTranscript`: `regions` in transcript order.
fn get_start_position_in_transcript(start: i64, end: i64, regions: &[Iv], negative: bool) -> i64 {
    let locus = if negative { end } else { start };
    let mut position = 1;
    for r in regions {
        if r.contains(locus, locus) {
            position += if negative { r.end - locus } else { locus - r.start };
            return position;
        }
        position += r.end - r.start + 1;
    }
    -1
}

fn get_aligned_end_position(allele_end: i64) -> FRes<i64> {
    if allele_end <= 0 {
        return Err(FErr::Fatal("java.lang.IllegalArgumentException: Genomic positions must be > 0.".to_string()));
    }
    Ok(ceil_div3(allele_end) * 3)
}

fn get_aligned_position(position: i64) -> i64 {
    if position > 0 {
        position - ((position - 1) % 3)
    } else {
        let adjusted = 1 - position;
        -(adjusted - ((adjusted - 1) % 3) + 1)
    }
}

fn is_in_frame_with_end_of_region(start_position: i64, region_length: i64) -> bool {
    if start_position > 0 {
        (region_length - start_position + 1) % 3 == 0
    } else {
        let pre = 1 - start_position;
        ((region_length + pre) - (start_position + pre) + 1) % 3 == 0
    }
}

/// `FuncotatorUtils.getIndelAdjustedAlleleChangeStartPosition`
fn get_indel_adjusted_allele_change_start_position(v: &Var, alt: &str) -> i64 {
    if type_of_variant(&v.ref_allele, alt) == VcType::Indel && !is_complex_indel(&v.ref_allele, alt) {
        let (r, a) = (v.ref_allele.as_bytes(), alt.as_bytes());
        let mut off = 0;
        while off < r.len() && off < a.len() && r[off] == a[off] {
            off += 1;
        }
        v.start + off as i64
    } else {
        v.start
    }
}

/// `GATKVariantContextUtils.typeOfVariant(ref, allele)`
fn type_of_variant(r: &str, a: &str) -> VcType {
    if is_symbolic(a) {
        return VcType::Symbolic;
    }
    if a == SPAN_DEL {
        return VcType::NoVariation;
    }
    if r.len() == a.len() {
        if r == a {
            VcType::NoVariation
        } else if a.len() == 1 || r.bytes().zip(a.bytes()).filter(|(x, y)| x != y).count() == 1 {
            VcType::Snp
        } else {
            VcType::Mnp
        }
    } else {
        VcType::Indel
    }
}

/// `GATKVariantContextUtils.isComplexIndel`
fn is_complex_indel(r: &str, a: &str) -> bool {
    if is_symbolic(a) || r.is_empty() || a.is_empty() || r.len() == a.len() || a.len() == 1 || r.len() == 1 {
        return false;
    }
    if a.len() > r.len() {
        !a.starts_with(r)
    } else {
        !r.starts_with(a)
    }
}

/// `FuncotatorUtils.getNonOverlappingAltAlleleBaseString`
fn get_non_overlapping_alt_allele_base_string(first: &str, second: &str, copy_ref_bases_when_alt_is_past_end: bool) -> String {
    let (f, s) = (first.as_bytes(), second.as_bytes());
    let mut sb: Vec<u8> = Vec::new();
    let max = f.len().max(s.len());
    let mut passed = false;
    if f.is_empty() || s.is_empty() {
        return String::new();
    }
    if f[0] != s[0] {
        for i in 0..max {
            let fb = if f.len() > i { Some(f[f.len() - 1 - i]) } else { None };
            let sb2 = if s.len() > i { Some(s[s.len() - 1 - i]) } else { None };
            match sb2 {
                None => {
                    if copy_ref_bases_when_alt_is_past_end {
                        sb.extend_from_slice(&f[..f.len() - i]);
                    }
                    break;
                }
                Some(c) if passed && Some(c) == fb => {
                    sb.extend_from_slice(&s[..s.len() - i]);
                    break;
                }
                Some(c) if Some(c) != fb => {
                    sb.push(c);
                    passed = true;
                }
                _ => {}
            }
        }
        sb.reverse();
    } else {
        for i in 0..max {
            let fb = f.get(i).copied();
            match s.get(i).copied() {
                None => {
                    if copy_ref_bases_when_alt_is_past_end {
                        sb.extend_from_slice(&f[i..]);
                    }
                    break;
                }
                Some(c) if passed && Some(c) == fb => {
                    sb.extend_from_slice(&s[i..]);
                    break;
                }
                Some(c) if Some(c) != fb => {
                    sb.push(c);
                    passed = true;
                }
                _ => {}
            }
        }
    }
    String::from_utf8(sb).unwrap()
}

/// `GencodeFuncotationFactory.getGenomeChangeString`
fn get_genome_change_string(v: &Var, alt: &str) -> String {
    let r = &v.ref_allele;
    let (rl, al) = (allele_len(r), allele_len(alt));
    let alt_bases = base_string(alt);
    if rl < al {
        format!("g.{}:{}_{}ins{}", v.contig, v.start, v.start + 1, get_non_overlapping_alt_allele_base_string(r, alt_bases, false))
    } else if rl > al {
        let clean = get_non_overlapping_alt_allele_base_string(r, alt_bases, true);
        let (s, e) = (v.start + 1, v.start + rl - 1);
        if s == e {
            format!("g.{}:{}del{}", v.contig, s, clean)
        } else {
            format!("g.{}:{}_{}del{}", v.contig, s, e, clean)
        }
    } else if rl == 1 {
        format!("g.{}:{}{}>{}", v.contig, v.start, r, alt_bases)
    } else {
        format!("g.{}:{}_{}{}>{}", v.contig, v.start, v.start + rl - 1, r, alt_bases)
    }
}

/// `GencodeFuncotationFactory.getVariantType`
fn get_variant_type(r: &str, alt: &str) -> &'static str {
    let (rl, al) = (allele_len(r), allele_len(alt));
    if al > rl {
        "INS"
    } else if alt == SPAN_DEL || alt == "." || is_symbolic(alt) {
        "NA"
    } else if al < rl {
        "DEL"
    } else {
        match rl {
            1 => "SNP",
            2 => "DNP",
            3 => "TNP",
            _ => "ONP",
        }
    }
}

/// `FuncotatorUtils.getCodingSequenceChangeString`
#[allow(clippy::too_many_arguments)]
fn get_coding_sequence_change_string(cs_start: i64, r: &str, a: &str, negative: bool, exon_start: Option<i64>, exon_end: Option<i64>, allele_start: Option<i64>) -> FRes<String> {
    let (rl, al) = (r.len() as i64, a.len() as i64);
    if rl == al && r != a {
        if al > 1 {
            Ok(format!("c.{}_{}{}>{}", cs_start, cs_start + rl - 1, r, a))
        } else {
            Ok(format!("c.{cs_start}{r}>{a}"))
        }
    } else if rl < al {
        if negative {
            Ok(format!("c.{}_{}ins{}", cs_start - 1, cs_start, sub(a, 0, al - 1)?.to_uppercase()))
        } else {
            Ok(format!("c.{}_{}ins{}", cs_start, cs_start + 1, sub_from(a, rl)?.to_uppercase()))
        }
    } else {
        let mut start = cs_start + al;
        let mut end = cs_start + rl - 1;
        let mut deleted = sub_from(r, al)?.to_uppercase();
        if negative {
            start -= 1;
            end -= 1;
            deleted = sub(r, 0, rl - 1)?.to_uppercase();
        }
        if let (Some(es), Some(ee), Some(allele_start)) = (exon_start, exon_end, allele_start) {
            let cds_exon_start = cs_start - (allele_start - es);
            let cds_exon_end = cds_exon_start + (ee - es);
            start = start.max(cds_exon_start);
            end = end.min(cds_exon_end);
        }
        let bound = if start == end { String::new() } else { format!("_{end}") };
        Ok(format!("c.{start}{bound}del{deleted}"))
    }
}

/// `FuncotatorUtils.getAlternateSequence`
fn get_alternate_sequence(reference: &str, allele_start_pos: i64, r: &str, a: &str) -> FRes<String> {
    if allele_start_pos <= 0 {
        return Err(FErr::Fatal("java.lang.IllegalArgumentException: Genome positions must be > 0.".to_string()));
    }
    let i = allele_start_pos - 1;
    Ok(format!("{}{}{}", sub(reference, 0, i)?, a, sub_from(reference, i + r.len() as i64)?))
}

/// `FuncotatorUtils.getAlignedAlleleSequence`
fn get_aligned_allele_sequence(coding: &str, aligned_start: i64, aligned_stop: i64, negative: bool) -> FRes<String> {
    if aligned_start <= 0 || aligned_stop <= 0 {
        return Err(FErr::Fatal("java.lang.IllegalArgumentException: Genome positions must be > 0.".to_string()));
    }
    let len = coding.len() as i64;
    if !negative {
        if aligned_stop > len {
            return Err(FErr::Tcs(format!("Gencode transcript ends at position {aligned_stop} but codingSequence is only {len} bases long!")));
        }
        Ok(sub(coding, aligned_start - 1, aligned_stop)?.to_string())
    } else {
        let (start, end) = (len - aligned_stop, len - aligned_start + 1);
        if end > len {
            return Err(FErr::Tcs(format!("Gencode transcript ends at position {end} but codingSequence is only {len} bases long!")));
        }
        Ok(revcomp(sub(coding, start, end)?))
    }
}

/// `FuncotatorUtils.getAlignedCodingSequenceAllele` (always called with the positive strand)
fn get_aligned_coding_sequence_allele(coding: &str, aligned_start: i64, aligned_stop: i64, r: &str, ref_start: i64) -> FRes<String> {
    if ref_start <= 0 {
        return Err(FErr::Fatal("java.lang.IllegalArgumentException: Genome positions must be > 0.".to_string()));
    }
    let mut aligned = get_aligned_allele_sequence(coding, aligned_start, aligned_stop, false)?;
    let expected = sub(coding, ref_start - 1, ref_start - 1 + r.len() as i64)?;
    if expected != r {
        let substituted = get_alternate_sequence(coding, ref_start, r, r)?;
        aligned = get_aligned_allele_sequence(&substituted, aligned_start, aligned_stop, false)?;
    }
    Ok(aligned)
}

/// `FuncotatorUtils.getAlignedRefAllele`
fn get_aligned_ref_allele(snippet: &str, padding: i64, r: &str, a: &str, cs_ref_start: i64, aligned_ref_start: i64, negative: bool) -> FRes<String> {
    if aligned_ref_start > cs_ref_start {
        return Err(FErr::Fatal("java.lang.IllegalStateException: The alignedRefAlleleStart must be less than or equal to codingSequenceRefAlleleStart!".to_string()));
    }
    let extra = cs_ref_start - aligned_ref_start;
    let indel_adjustment = if r.len() != a.len() { 1 } else { 0 };
    let mut start_index = if negative { padding - extra } else { padding - extra - indel_adjustment };
    if start_index < 0 {
        start_index = 0;
    }
    let end_exclusive = start_index + ceil_div3(extra + r.len() as i64) * 3;
    let mut aligned = sub(snippet, start_index, end_exclusive)?.to_string();
    let computed = sub(&aligned, extra, extra + r.len() as i64)?;
    if computed != r {
        let substituted = get_alternate_sequence(snippet, padding + 1, r, r)?;
        aligned = sub(&substituted, start_index, end_exclusive)?.to_string();
    }
    Ok(aligned)
}

/// `FuncotatorUtils.getTranscriptAlleleStartPosition`
fn get_transcript_allele_start_position(v: &Var, exons: &[Exon], negative: bool) -> FRes<i64> {
    let mut list: Vec<Iv> = if !negative { exons.iter().map(|e| e.iv).filter(|e| e.start <= v.start).collect() } else { exons.iter().map(|e| e.iv).filter(|e| e.end >= v.start).collect() };
    if !negative {
        list.sort_by_key(|e| e.start);
    } else {
        list.sort_by_key(|e| std::cmp::Reverse(e.start));
    }
    let Some(last) = list.last() else { return Err(FErr::Fatal("java.lang.IndexOutOfBoundsException: Index -1 out of bounds for length 0".to_string())) };
    let mut position = if !negative { v.start - last.start + 1 } else { last.end - v.start + 1 };
    for e in &list[..list.len() - 1] {
        position += e.end - e.start + 1;
    }
    Ok(position)
}

/// `FuncotatorUtils.getOverlappingExonPositions`: the last region overlapping the variant.
fn get_overlapping_exon_positions(v: &Var, regions: &[Iv]) -> Option<Iv> {
    regions.iter().rev().find(|r| r.overlaps(v.start, v.end)).copied()
}

fn create_capitalized_alternate_allele_insertion_codon_change_string(aligned_alt_cs: &str, alt: &str, starting_offset: i64) -> FRes<String> {
    let b = aligned_alt_cs.as_bytes();
    let get = |i: i64| -> FRes<char> { b.get(i as usize).map(|&c| c as char).ok_or_else(|| FErr::Fatal(format!("java.lang.StringIndexOutOfBoundsException: index {i}, length {}", b.len()))) };
    let mut sb = String::new();
    let new_offset = starting_offset + 1;
    let mut i = 0i64;
    while i < new_offset {
        sb.push(get(i)?.to_ascii_lowercase());
        i += 1;
    }
    while (i - new_offset) < (alt.len() as i64 - 1) {
        sb.push(get(i)?.to_ascii_uppercase());
        i += 1;
    }
    while i < b.len() as i64 {
        sb.push(get(i)?.to_ascii_lowercase());
        i += 1;
    }
    Ok(sb)
}

/// `FuncotatorUtils.isStartCodonIndel`
fn is_start_codon_indel(sc: &SeqComp, start_codon: Option<Iv>) -> bool {
    match start_codon {
        Some(codon) if sc.reference_allele.len() != sc.alternate_allele.len() => codon.overlaps(sc.allele_start + 1, sc.allele_start + sc.reference_allele.len() as i64),
        _ => false,
    }
}

/// `FuncotatorUtils.getCodonChangeString`
fn get_codon_change_string(sc: &SeqComp, start_codon: Option<Iv>) -> FRes<String> {
    let ref_cs = &sc.aligned_coding_sequence_reference_allele;
    let alt_cs = &sc.aligned_coding_sequence_alternate_allele;
    if ref_cs.len() == alt_cs.len() && ref_cs != alt_cs {
        // getCodonChangeStringForOnp
        let (mut r, mut a) = (String::new(), String::new());
        for (x, y) in ref_cs.bytes().zip(alt_cs.bytes()) {
            if x != y {
                r.push((x as char).to_ascii_uppercase());
                a.push((y as char).to_ascii_uppercase());
            } else {
                let c = (x as char).to_ascii_lowercase();
                r.push(c);
                a.push(c);
            }
        }
        return Ok(if sc.aligned_coding_sequence_allele_start == sc.aligned_reference_allele_stop {
            format!("c.({}){r}>{a}", sc.aligned_coding_sequence_allele_start)
        } else {
            format!("c.({}-{}){r}>{a}", sc.aligned_coding_sequence_allele_start, sc.aligned_reference_allele_stop)
        });
    }
    let between = is_indel_between_codons(sc.coding_sequence_allele_start, sc.aligned_coding_sequence_allele_start, &sc.reference_allele, sc.negative);
    let is_insertion = ref_cs.len() < alt_cs.len();
    let mut codon_start = sc.aligned_coding_sequence_allele_start;
    let mut codon_end = sc.aligned_coding_sequence_allele_start + ref_cs.len() as i64 - 1;
    let mut ref_codon = ref_cs.to_lowercase();
    if is_start_codon_indel(sc, start_codon) {
        return Ok(String::new());
    }
    if is_frameshift(ref_cs.len() as i64, alt_cs.len() as i64) {
        // getCodonChangeStringForFrameShifts
        if sc.coding_sequence_allele_start % 3 == 0 {
            if is_insertion {
                if !sc.negative {
                    codon_start += 3;
                    codon_end += 3;
                    ref_codon = sub(sc.transcript_coding_sequence.as_deref().unwrap_or(""), codon_start - 1, codon_end)?.to_lowercase();
                }
            } else if !sc.negative {
                codon_start += 3;
                ref_codon = sub_from(&ref_codon, 3)?.to_string();
            } else {
                codon_end -= 3;
                ref_codon = sub(&ref_codon, 0, ref_codon.len() as i64 - 3)?.to_string();
            }
        }
        return Ok(format!("c.({codon_start}-{codon_end}){ref_codon}fs"));
    }
    let capitalized = |sc: &SeqComp| {
        create_capitalized_alternate_allele_insertion_codon_change_string(
            alt_cs,
            &sc.alternate_allele,
            sc.coding_sequence_allele_start - sc.aligned_coding_sequence_allele_start - if sc.negative { 1 } else { 0 },
        )
    };
    if is_insertion {
        // getCodonChangeStringForInsertion
        if between {
            // getAdjacentReferenceCodon
            let tcs = sc.transcript_coding_sequence.as_deref().unwrap_or("");
            let adjacent = if !sc.negative {
                let endex = sc.aligned_reference_allele_stop + 3;
                if endex >= tcs.len() as i64 {
                    String::new()
                } else {
                    sub(tcs, sc.aligned_reference_allele_stop, endex)?.to_string()
                }
            } else if sc.aligned_coding_sequence_allele_start == 1 {
                String::new()
            } else {
                sub(tcs, sc.aligned_coding_sequence_allele_start - 1 - 3, sc.aligned_coding_sequence_allele_start - 1)?.to_string()
            };
            if adjacent.is_empty() {
                Ok(format!("c.({}-{}){}>{}", sc.aligned_coding_sequence_allele_start, sc.aligned_coding_sequence_allele_start + ref_cs.len() as i64 - 1, ref_cs.to_lowercase(), capitalized(sc)?))
            } else if !sc.negative {
                let next = adjacent.to_lowercase();
                Ok(format!(
                    "c.({}-{}){next}>{}{next}",
                    sc.aligned_coding_sequence_allele_start + 3,
                    sc.aligned_coding_sequence_allele_start + 3 + 2,
                    sub_from(&sc.aligned_alternate_allele, 3)?
                ))
            } else {
                let prev = adjacent.to_lowercase();
                codon_start -= 3;
                let alt_codon = sub(&sc.aligned_alternate_allele, 0, sc.aligned_alternate_allele.len() as i64 - 3)?;
                Ok(format!("c.({codon_start}-{codon_end}){prev}{}>{prev}{}{}", ref_codon.to_lowercase(), alt_codon.to_uppercase(), ref_codon.to_lowercase()))
            }
        } else {
            Ok(format!("c.({codon_start}-{codon_end}){ref_codon}>{}", capitalized(sc)?))
        }
    } else {
        // getCodonChangeStringForDeletion
        if between {
            if !sc.negative {
                codon_start += 3;
                ref_codon = sub_from(&ref_codon, 3)?.to_string();
            } else {
                codon_end -= 3;
                ref_codon = sub(&ref_codon, 0, ref_codon.len() as i64 - 3)?.to_string();
            }
            Ok(format!("c.({codon_start}-{codon_end}){ref_codon}del"))
        } else {
            Ok(format!("c.({codon_start}-{codon_end}){ref_codon}>{}", alt_cs.to_lowercase()))
        }
    }
}

/// `FuncotatorUtils.renderProteinChangeString`
fn render_protein_change_string(sc: &SeqComp, start_codon: Option<Iv>) -> String {
    let p = sc.protein.as_ref().unwrap();
    let (r, a) = (&p.ref_aa_seq, &p.alt_aa_seq);
    let (s, e) = (p.aa_start_pos, p.aa_end_pos);
    let (rl, al) = (sc.reference_allele.len() as i64, sc.alternate_allele.len() as i64);
    if is_start_codon_indel(sc, start_codon) {
        String::new()
    } else if is_frameshift(rl, al) {
        format!("p.{r}{s}fs")
    } else if rl < al {
        if s == e {
            format!("p.{r}{s}{a}")
        } else if r.is_empty() {
            format!("p.{s}_{e}ins{a}")
        } else {
            format!("p.{s}_{e}{r}>{a}")
        }
    } else if rl > al {
        if s != e {
            format!("p.{s}_{e}{r}>{a}")
        } else {
            format!("p.{r}{s}del")
        }
    } else if s != e {
        format!("p.{s}_{e}{r}>{a}")
    } else {
        format!("p.{r}{s}{a}")
    }
}

/// `FuncotatorUtils.createSpliceSiteCodonChange`
fn create_splice_site_codon_change(variant_start: i64, exon_number: i32, exon_start: i64, exon_end: i64, negative: bool, offset_indel_adjustment: i64) -> FRes<String> {
    if exon_number <= 0 {
        return Err(FErr::Fatal("java.lang.IllegalArgumentException: Exon number must be > 0.".to_string()));
    }
    let mut plus = false;
    let mut offset = exon_start - variant_start;
    if offset.abs() > (variant_start - exon_end).abs() {
        offset = variant_start - exon_end;
        plus = true;
    }
    offset = offset.abs();
    if negative {
        plus = !plus;
    }
    if plus {
        offset += offset_indel_adjustment;
    } else {
        offset -= offset_indel_adjustment;
    }
    if offset < 0 {
        offset = -offset;
        plus = !plus;
    }
    Ok(format!("c.e{exon_number}{}{offset}", if plus { '+' } else { '-' }))
}

/// `FuncotatorUtils.createIntronicCDnaString`
fn create_intronic_cdna_string(variant_start: i64, exons: &[Exon], r: &str, a: &str) -> String {
    // getClosestExonIndex
    let mut index: Option<usize> = None;
    let mut dist = i64::MAX;
    for (i, e) in exons.iter().enumerate() {
        for p in [e.iv.start, e.iv.end] {
            let d = (variant_start - p).abs();
            if d < dist {
                index = Some(i);
                dist = d;
            }
        }
    }
    match index {
        Some(i) => {
            let (sd, ed) = (variant_start - exons[i].iv.start, variant_start - exons[i].iv.end);
            let off = if sd.abs() <= ed.abs() { sd } else { ed };
            format!("c.e{}{}{}{}>{}", i + 1, if off < 0 { "-" } else { "+" }, off.abs(), r, a)
        }
        None => "NA".to_string(),
    }
}

// ------------------------------------------------------------------------------------------------------------
// GencodeFuncotationFactory
// ------------------------------------------------------------------------------------------------------------

/// `getSortedCdsAndStartStopPositions`
fn get_sorted_cds_and_start_stop_positions(t: &Transcript) -> Vec<Iv> {
    let mut regions = Vec::with_capacity(t.exons.len());
    for e in &t.exons {
        if let Some(cds) = e.cds {
            if let Some(sc) = e.start_codon {
                if !cds.contains(sc.start, sc.end) {
                    regions.push(sc);
                }
            }
            regions.push(cds);
            if let Some(sc) = e.stop_codon {
                if !cds.contains(sc.start, sc.end) {
                    regions.push(sc);
                }
            }
        } else if let Some(sc) = e.start_codon {
            regions.push(sc);
        } else if let Some(sc) = e.stop_codon {
            regions.push(sc);
        }
    }
    if t.negative {
        regions.sort_by_key(|r| std::cmp::Reverse(r.start));
    }
    regions
}

/// `getBasesChangedIntervalIgnoringLeadingVcfContextBase`
fn get_bases_changed_interval(v: &Var, alt: &str) -> FRes<Iv> {
    if type_of_variant(&v.ref_allele, alt) == VcType::Indel {
        let adjusted = get_indel_adjusted_allele_change_start_position(v, alt);
        let end = if v.ref_allele.len() < alt.len() { v.end + (alt.len() as i64 - (adjusted - v.start)) } else { v.end };
        if adjusted > end {
            return Err(FErr::Fatal(format!("java.lang.IllegalArgumentException: Invalid interval. Contig:{} start:{adjusted} end:{end}", v.contig)));
        }
        Ok(Iv { start: adjusted, end })
    } else {
        Ok(Iv { start: v.start, end: v.end })
    }
}

fn adjust_locus_for_insertion(locus: i64, v: &Var, alt: &str, changed: Iv) -> i64 {
    if alt.len() > v.ref_allele.len() && locus > changed.start {
        locus + (changed.end - changed.start + 1)
    } else {
        locus
    }
}

enum Containing<'a> {
    Utr(Iv),
    Exon(&'a Exon),
    Transcript,
}

/// `getContainingGtfSubfeature`
fn get_containing_gtf_subfeature<'a>(v: &Var, t: &'a Transcript) -> Option<Containing<'a>> {
    if !(t.contig == v.contig && t.iv.contains(v.start, v.end)) {
        return None;
    }
    let mut sub: Option<Containing<'a>> = None;
    for u in &t.utrs {
        if u.overlaps(v.start, v.end) {
            sub = Some(Containing::Utr(*u));
        }
    }
    for e in &t.exons {
        if e.cds.is_some_and(|c| c.contains(v.start, v.end)) || e.start_codon.is_some_and(|c| c.overlaps(v.start, v.end)) || e.stop_codon.is_some_and(|c| c.overlaps(v.start, v.end)) {
            sub = Some(Containing::Exon(e));
        }
    }
    Some(sub.unwrap_or(Containing::Transcript))
}

fn convert_gene_transcript_type_to_variant_classification(t: &str) -> Vc {
    if t == "lincRNA" || t == "macro_lncRNA" {
        Vc::Lincrna
    } else {
        Vc::Rna
    }
}

/// `calculateGcContent`
fn calculate_gc_content(r: &str, alt: &str, reference: &mut RefCtx, window: i64) -> FRes<f64> {
    let leading = if allele_len(r) != allele_len(alt) { window - 1 } else { window };
    let bases = reference.window(leading, window)?;
    let gc = bases.iter().filter(|&&b| b == b'G' || b == b'C').count();
    Ok(gc as f64 / bases.len() as f64)
}

/// `FuncotatorUtils.createReferenceSnippet`: the bases on the given strand.
fn create_reference_snippet(r: &str, alt: &str, reference: &mut RefCtx, negative: bool, window: i64) -> FRes<String> {
    let adj = if allele_len(r) != allele_len(alt) { 1 } else { 0 };
    let start = (reference.start - window + adj).max(1);
    let end = reference.end + window;
    let bases = reference.bases(start, end)?;
    Ok(if negative { revcomp(&bases) } else { bases })
}

fn is_five_prime_utr(utr: Iv, t: &Transcript) -> bool {
    let Some(sc) = t.exons.iter().find_map(|e| e.start_codon) else { return false };
    if !t.negative {
        utr.start < sc.start && utr.end < sc.start
    } else {
        utr.start > sc.end && utr.end > sc.end
    }
}

fn condense(f: &GencodeFuncotation) -> String {
    if f.variant_classification != Some(Vc::Igr) {
        let mut s = format!("{}_{}_{}", f.hugo_symbol.as_deref().unwrap_or("null"), f.annotation_transcript.as_deref().unwrap_or("null"), f.variant_classification.map(|v| v.name()).unwrap_or("null"));
        if let Some(p) = &f.protein_change {
            if !(f.variant_classification == Some(Vc::Intron) || f.secondary_variant_classification == Some(Vc::Intron)) {
                s.push('_');
                s.push_str(p);
            }
        }
        s
    } else {
        "IGR_ANNOTATON".to_string()
    }
}

impl GencodeFactory {
    #[allow(clippy::too_many_arguments)]
    pub fn new(gtf_path: &std::path::Path, fasta_path: &std::path::Path, version: &str, name: &str, ncbi_build: Option<String>, mode: Mode, user_transcripts: HashSet<String>, is_b37: bool) -> FRes<GencodeFactory> {
        let tx_fasta = Fasta::open(fasta_path)?;
        // createTranscriptIdMap
        let mut tx_map = HashMap::new();
        for (name, &len) in tx_fasta.names.iter().zip(&tx_fasta.lengths) {
            let mut tokens: Vec<&str> = name.split('|').collect();
            while tokens.len() > 1 && tokens.last() == Some(&"") {
                tokens.pop();
            }
            let (mut cds, mut utr5) = ((0, 0), None);
            for f in &tokens {
                if f.starts_with("UTR5:") {
                    utr5 = Some(num_after(f, 5).ok_or_else(|| FErr::Fatal(format!("java.lang.IllegalStateException: No match found ({f})")))?);
                } else if f.starts_with("UTR3:") {
                    num_after(f, 5).ok_or_else(|| FErr::Fatal(format!("java.lang.IllegalStateException: No match found ({f})")))?;
                } else if f.starts_with("CDS:") {
                    cds = num_after(f, 4).ok_or_else(|| FErr::Fatal(format!("java.lang.IllegalStateException: No match found ({f})")))?;
                }
            }
            if cds.0 == 0 {
                cds.0 = 1;
            }
            if cds.1 == 0 {
                cds.1 = len;
            }
            for id in tokens {
                tx_map.insert(id.to_string(), TxInfo { map_key: name.clone(), cds_start: cds.0, cds_end: cds.1, has_5p_utr: utr5.is_some(), utr5_start: utr5.map_or(0, |u| u.0), utr5_end: utr5.map_or(0, |u| u.1) });
            }
        }
        Ok(GencodeFactory {
            name: name.to_string(),
            version: version.to_string(),
            ncbi_build,
            mode,
            user_transcripts,
            five_prime_flank: 5000,
            three_prime_flank: 0,
            splice_site_window: 2,
            prefer_mane: false,
            is_b37,
            severity: crate::funcotation::ALL_VC.iter().map(|v| (*v, v.default_severity())).collect(),
            overrides: Vec::new(),
            gtf: Gtf::open(gtf_path)?,
            tx_fasta,
            tx_map,
        })
    }

    pub fn supported_fields(&self) -> Vec<String> {
        GENCODE_FIELDS.iter().map(|f| format!("{}_{}_{}", self.name, self.version, f)).collect()
    }

    pub fn info_string(&self) -> String {
        format!("{} {} {}", self.name, self.version, self.mode.name())
    }

    fn blank(&self) -> GencodeFuncotation {
        GencodeFuncotation { data_source_name: self.name.clone(), version: self.version.clone(), ..Default::default() }
    }

    fn in_user_list(&self, f: &GencodeFuncotation) -> bool {
        match &f.annotation_transcript {
            Some(t) => {
                let t = tx_id_without_version(t);
                self.user_transcripts.iter().any(|u| tx_id_without_version(u) == t)
            }
            None => false,
        }
    }

    /// `TranscriptSelectionMode.getComparator`
    fn compare(&self, a: &GencodeFuncotation, b: &GencodeFuncotation) -> Ordering {
        let by_user = || match (self.in_user_list(a), self.in_user_list(b)) {
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
            _ => Ordering::Equal,
        };
        let igr = |f: &GencodeFuncotation| f.variant_classification == Some(Vc::Igr);
        let by_igr = || match (igr(a), igr(b)) {
            (false, true) => Ordering::Less,
            (true, false) => Ordering::Greater,
            _ => Ordering::Equal,
        };
        let sev = |f: &GencodeFuncotation| f.variant_classification.map_or(i32::MAX, |v| self.severity[&v]);
        let by_vc = || sev(a).cmp(&sev(b));
        let pc = |f: &GencodeFuncotation| f.gene_transcript_type.as_deref() == Some("protein_coding");
        let by_pc = || match (pc(a), pc(b)) {
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
            _ => Ordering::Equal,
        };
        fn nulls_last<T: Ord>(a: &Option<T>, b: &Option<T>, cmp: impl Fn(&T, &T) -> Ordering) -> Ordering {
            match (a, b) {
                (Some(_), None) => Ordering::Less,
                (None, Some(_)) => Ordering::Greater,
                (None, None) => Ordering::Equal,
                (Some(x), Some(y)) => cmp(x, y),
            }
        }
        let by_level = || nulls_last(&a.locus_level, &b.locus_level, |x, y| x.cmp(y));
        let by_appris = || nulls_last(&a.appris_rank, &b.appris_rank, |x, y| x.cmp(y));
        let by_len = || nulls_last(&a.transcript_length, &b.transcript_length, |x, y| y.cmp(x));
        let by_name = || match (&a.annotation_transcript, &b.annotation_transcript) {
            (Some(_), None) => Ordering::Less,
            (None, Some(_)) => Ordering::Greater,
            (None, None) => Ordering::Less,
            (Some(x), Some(y)) => x.as_bytes().cmp(y.as_bytes()),
        };
        if self.mode == Mode::BestEffect {
            by_user().then_with(by_igr).then_with(by_vc).then_with(by_pc).then_with(by_level).then_with(by_appris).then_with(by_len).then_with(by_name)
        } else {
            by_user().then_with(by_pc).then_with(by_level).then_with(by_appris).then_with(by_igr).then_with(by_vc).then_with(by_len).then_with(by_name)
        }
    }

    /// `DataSourceFuncotationFactory.createFuncotations` for the GENCODE factory.
    pub fn create_funcotations(&mut self, v: &Var, reference: &mut RefCtx) -> FRes<Vec<GencodeFuncotation>> {
        let pad = self.five_prime_flank.max(self.three_prime_flank);
        let contig = if self.is_b37 { crate::datasources::hg19_to_b37(&v.contig) } else { v.contig.clone() };
        let genes = self.gtf.query(&contig, (v.start - pad).max(1), v.end + pad)?;
        if genes.is_empty() {
            // createDefaultFuncotationsOnVariant: no override values
            return v.alts.iter().map(|alt| self.create_igr_funcotation(v, alt, reference)).collect();
        }
        let mut out = Vec::new();
        for alt in &v.alts {
            let list = self.create_gencode_funcotations_by_all_transcripts(v, reference, alt, &genes)?;
            if list.is_empty() {
                out.push(self.create_igr_funcotation(v, alt, reference)?);
            } else {
                out.extend(list);
            }
        }
        for f in &mut out {
            for (k, val) in &self.overrides {
                f.set_override(k, val)?;
            }
        }
        Ok(out)
    }

    fn create_gencode_funcotations_by_all_transcripts(&mut self, v: &Var, reference: &mut RefCtx, alt: &str, genes: &[std::rc::Rc<Gene>]) -> FRes<Vec<GencodeFuncotation>> {
        let mut list: Vec<GencodeFuncotation> = Vec::new();
        for g in genes {
            let has_tag = |t: &Transcript, tag: &str| t.tags.iter().any(|x| x == tag);
            let mut transcripts: Vec<&Transcript> = Vec::new();
            if self.prefer_mane {
                transcripts = g.transcripts.iter().filter(|t| has_tag(t, "MANE_Plus_Clinical")).collect();
                if transcripts.is_empty() {
                    transcripts = g.transcripts.iter().filter(|t| has_tag(t, "MANE_Select")).collect();
                }
            }
            if transcripts.is_empty() {
                transcripts = g.transcripts.iter().filter(|t| has_tag(t, "basic")).collect();
            }
            for t in transcripts {
                match self.create_gencode_funcotation_on_single_transcript(v, alt, reference, t) {
                    Ok(Some(f)) => list.push(f),
                    Ok(None) => {}
                    Err(FErr::Tcs(m)) => {
                        eprintln!("ERROR GencodeFuncotationFactory - Problem creating a GencodeFuncotation on transcript {} for variant: {}:{}-{}({}* -> {}): {m}", t.id, v.contig, v.start, v.end, v.ref_allele, alt);
                        list.push(self.create_default_funcotations_on_problem_variant(v, alt, reference, t)?);
                    }
                    Err(e) => return Err(e),
                }
            }
        }
        if !list.is_empty() {
            list.sort_by(|a, b| self.compare(a, b));
            // populateOtherTranscriptsMapForFuncotation
            let mut condensed: Vec<(Option<String>, String)> = Vec::new();
            for f in &list {
                let c = condense(f);
                match condensed.iter_mut().find(|(k, _)| *k == f.annotation_transcript) {
                    Some(e) => e.1 = c,
                    None => condensed.push((f.annotation_transcript.clone(), c)),
                }
            }
            for f in &mut list {
                f.other_transcripts = Some(condensed.iter().filter(|(k, _)| *k != f.annotation_transcript).map(|(_, c)| c.clone()).collect());
            }
        }
        if self.mode != Mode::All && !list.is_empty() {
            list.truncate(1);
        }
        Ok(list)
    }

    fn create_default_funcotations_on_problem_variant(&mut self, v: &Var, alt: &str, reference: &mut RefCtx, t: &Transcript) -> FRes<GencodeFuncotation> {
        let mut f = self.trivial(v, alt, t);
        let snippet = create_reference_snippet(&v.ref_allele, alt, reference, t.negative, REFERENCE_WINDOW)?;
        f.reference_context = Some(if t.negative { revcomp(&snippet) } else { snippet });
        f.gc_content = Some(calculate_gc_content(&v.ref_allele, alt, reference, GC_CONTENT_WINDOW)?);
        f.variant_classification = Some(Vc::CouldNotDetermine);
        Ok(f)
    }

    /// `createGencodeFuncotationBuilderWithTrivialFieldsPopulated`
    fn trivial(&self, v: &Var, alt: &str, t: &Transcript) -> GencodeFuncotation {
        let mut f = self.blank();
        f.ref_allele = Some(v.ref_allele.clone());
        f.transcript_strand = Some(if t.negative { "-" } else { "+" });
        f.hugo_symbol = Some(t.gene_name.clone());
        f.ncbi_build = self.ncbi_build.clone();
        f.chromosome = Some(t.contig.clone());
        f.start = v.start;
        f.gene_transcript_type = t.transcript_type.clone();
        f.end = v.end;
        f.variant_type = Some(get_variant_type(&v.ref_allele, alt));
        f.tumor_seq_allele2 = Some(base_string(alt).to_string());
        f.genome_change = Some(get_genome_change_string(v, alt));
        f.annotation_transcript = Some(t.id.clone());
        f.locus_level = Some(t.level.as_deref().and_then(|l| l.parse().ok()).unwrap_or(0));
        f.appris_rank = t.tags.iter().filter_map(|tag| APPRIS.iter().position(|a| a == tag)).min();
        f.transcript_length = Some(t.exons.iter().map(|e| e.iv.len()).sum());
        f
    }

    fn create_gencode_funcotation_on_single_transcript(&mut self, v: &Var, alt: &str, reference: &mut RefCtx, t: &Transcript) -> FRes<Option<GencodeFuncotation>> {
        let Some(containing) = get_containing_gtf_subfeature(v, t) else {
            let same_contig = t.contig == v.contig;
            if same_contig && t.iv.overlaps(v.start, v.end) {
                return Err(FErr::Tcs(format!("Variant overlaps transcript but is not completely contained within it. Funcotator cannot currently handle this case. Transcript: {}  Variant: {}", t.id, v.describe())));
            }
            let left = |flank: i64| same_contig && v.end < t.iv.start && t.iv.start - v.end <= flank;
            let right = |flank: i64| same_contig && v.start > t.iv.end && v.start - t.iv.end <= flank;
            let five = if t.negative { right(self.five_prime_flank) } else { left(self.five_prime_flank) };
            let three = if t.negative { left(self.three_prime_flank) } else { right(self.three_prime_flank) };
            return if five {
                Ok(Some(self.create_flank_funcotation(v, alt, t, reference, Vc::FivePrimeFlank)?))
            } else if three {
                Ok(Some(self.create_flank_funcotation(v, alt, t, reference, Vc::ThreePrimeFlank)?))
            } else {
                Ok(None)
            };
        };
        // checkForAndCreateSpecialAlleleFuncotation
        if is_symbolic(alt) || alt == SPAN_DEL {
            return Ok(Some(self.create_funcotation_for_symbolic_alt_allele(v, alt, t, reference, Vc::CouldNotDetermine)?));
        }
        if v.ref_allele.contains('N') || alt.contains('N') {
            // createFuncotationForMaskedBases: the same fields as for a symbolic allele
            return Ok(Some(self.create_funcotation_for_symbolic_alt_allele(v, alt, t, reference, Vc::CouldNotDetermine)?));
        }
        let regions = get_sorted_cds_and_start_stop_positions(t);
        let start_pos = get_start_position_in_transcript(v.start, v.end, &regions, t.negative);
        match containing {
            Containing::Exon(exon) => {
                if start_pos == -1 {
                    return Err(FErr::Tcs("Cannot yet handle indels starting outside an exon and ending within an exon.".to_string()));
                }
                if t.gene_type == "protein_coding" {
                    Ok(Some(self.create_coding_region_funcotation_for_protein_coding_feature(v, alt, reference, t, exon, &regions)?))
                } else {
                    Ok(Some(self.create_coding_region_funcotation_for_non_protein_coding_feature(v, alt, reference, t, exon, &regions)?))
                }
            }
            Containing::Utr(utr) => Ok(Some(self.create_utr_funcotation(v, alt, reference, t, utr)?)),
            Containing::Transcript => Ok(Some(self.create_intron_funcotation(v, alt, reference, t)?)),
        }
    }

    fn set_transcript_position(v: &Var, alt: &str, tx_start: i64, f: &mut GencodeFuncotation) {
        f.transcript_start_pos = Some(tx_start);
        let rl = v.ref_allele.len() as i64;
        if rl == 1 {
            f.transcript_end_pos = Some(tx_start);
        } else {
            let indel_offset = if rl != allele_len(alt) { 1 } else { 0 };
            f.transcript_end_pos = Some(tx_start + rl - indel_offset - 1);
        }
    }

    fn create_coding_region_funcotation_for_non_protein_coding_feature(&mut self, v: &Var, alt: &str, reference: &mut RefCtx, t: &Transcript, exon: &Exon, regions: &[Iv]) -> FRes<GencodeFuncotation> {
        let mut f = self.trivial(v, alt, t);
        f.transcript_exon = Some(exon.number);
        let tx_start = get_transcript_allele_start_position(v, &t.exons, t.negative)?;
        Self::set_transcript_position(v, alt, tx_start, &mut f);
        let snippet = create_reference_snippet(&v.ref_allele, alt, reference, t.negative, REFERENCE_WINDOW)?;
        f.reference_context = Some(if t.negative { revcomp(&snippet) } else { snippet });
        let overlap = get_overlapping_exon_positions(v, regions);
        f.gc_content = Some(calculate_gc_content(&v.ref_allele, alt, reference, GC_CONTENT_WINDOW)?);
        f.cdna_change = Some(get_coding_sequence_change_string(
            get_start_position_in_transcript(v.start, v.end, regions, t.negative),
            &strand_corrected(&v.ref_allele, t.negative),
            &strand_corrected(alt, t.negative),
            t.negative,
            overlap.map(|o| o.start),
            overlap.map(|o| o.start),
            overlap.map(|_| v.start),
        )?);
        f.variant_classification = Some(convert_gene_transcript_type_to_variant_classification(&t.gene_type));
        Ok(f)
    }

    fn create_coding_region_funcotation_for_protein_coding_feature(&mut self, v: &Var, alt: &str, reference: &mut RefCtx, t: &Transcript, exon: &Exon, regions: &[Iv]) -> FRes<GencodeFuncotation> {
        let variant_type = get_variant_type(&v.ref_allele, alt);
        let mut f = self.trivial(v, alt, t);
        f.transcript_exon = Some(exon.number);
        let sc = self.create_sequence_comparison(v, alt, reference, t, regions)?;
        Self::set_transcript_position(v, alt, sc.transcript_allele_start, &mut f);
        f.reference_context = Some(if sc.negative { revcomp(&sc.reference_bases) } else { sc.reference_bases.clone() });
        f.gc_content = Some(sc.gc_content);
        f.cdna_change = Some(get_coding_sequence_change_string(sc.coding_sequence_allele_start, &sc.reference_allele, &sc.alternate_allele, sc.negative, Some(sc.exon_start), Some(sc.exon_end), Some(sc.allele_start))?);
        if sc.transcript_coding_sequence.is_some() {
            f.codon_change = Some(get_codon_change_string(&sc, exon.start_codon)?);
            f.protein_change = Some(render_protein_change_string(&sc, exon.start_codon));
            let vc = self.create_variant_classification(v, alt, variant_type, exon, t.exons.len(), &sc)?;
            f.variant_classification = Some(vc);
            if vc == Vc::SpliceSite {
                f.secondary_variant_classification = Some(Self::get_variant_classification_for_coding_region(v, alt, variant_type, &sc)?);
            }
        } else {
            eprintln!("WARN  GencodeFuncotationFactory - Attempted to process transcript information for transcript WITHOUT sequence data.  Ignoring sequence information for Gencode Transcript ID: {}", t.id);
            f.variant_classification = Some(convert_gene_transcript_type_to_variant_classification(&t.gene_type));
        }
        Ok(f)
    }

    fn create_variant_classification(&self, v: &Var, alt: &str, variant_type: &str, exon: &Exon, n_exons: usize, sc: &SeqComp) -> FRes<Vc> {
        let real = get_bases_changed_interval(v, alt)?;
        if exon.stop_codon.is_some_and(|c| c.overlaps(real.start, real.end)) {
            let s = &sc.aligned_coding_sequence_alternate_allele;
            let mut found = false;
            let mut i = 0;
            while i + 2 < s.len() {
                if aa::eukaryotic(&s[i..i + 3]) == Some(aa::STOP) {
                    found = true;
                    break;
                }
                i += 3;
            }
            if !found {
                return Ok(Vc::Nonstop);
            }
        }
        let n = n_exons as i32;
        let internal = exon.number != 1 && exon.number != n;
        let left_check = internal || (sc.negative && exon.number == 1) || (!sc.negative && exon.number == n);
        let right_check = internal || (!sc.negative && exon.number == 1) || (sc.negative && exon.number == n);
        let adj_start = adjust_locus_for_insertion(exon.iv.start, v, alt, real);
        let adj_end = adjust_locus_for_insertion(exon.iv.end, v, alt, real);
        let w = self.splice_site_window;
        let adj = if w > 0 { 1 } else { 0 };
        let overlaps_left = left_check && Iv { start: adj_start - w, end: adj_start + (w - adj) }.overlaps(real.start, real.end);
        let overlaps_right = right_check && Iv { start: adj_end - w + 1, end: adj_end + (w - adj) + 1 }.overlaps(real.start, real.end);
        if overlaps_left || overlaps_right {
            Ok(Vc::SpliceSite)
        } else if exon.start_codon.is_some_and(|c| c.overlaps(real.start, real.end)) {
            Ok(match variant_type {
                "INS" => Vc::StartCodonIns,
                "DEL" => Vc::StartCodonDel,
                _ => Vc::StartCodonSnp,
            })
        } else {
            Self::get_variant_classification_for_coding_region(v, alt, variant_type, sc)
        }
    }

    fn get_variant_classification_for_coding_region(v: &Var, alt: &str, variant_type: &str, sc: &SeqComp) -> FRes<Vc> {
        let fs = is_frameshift(v.ref_allele.len() as i64, alt.len() as i64);
        Ok(match variant_type {
            "INS" => {
                if fs {
                    Vc::FrameShiftIns
                } else {
                    Vc::InFrameIns
                }
            }
            "DEL" => {
                if fs {
                    Vc::FrameShiftDel
                } else {
                    Vc::InFrameDel
                }
            }
            _ => {
                // getVarClassFromEqualLengthCodingRegions
                let p = sc.protein.as_ref().unwrap();
                let (r, a) = (p.ref_aa_seq.as_bytes(), p.alt_aa_seq.as_bytes());
                let mut vc = Vc::Silent;
                for i in 0..a.len() {
                    let Some(&rc) = r.get(i) else { return Err(FErr::Fatal(format!("java.lang.StringIndexOutOfBoundsException: index {i}, length {}", r.len()))) };
                    if a[i] != rc {
                        if a[i] == b'*' {
                            vc = Vc::Nonsense;
                            break;
                        }
                        vc = Vc::Missense;
                    }
                }
                vc
            }
        })
    }

    fn create_sequence_comparison(&mut self, v: &Var, alt: &str, reference: &mut RefCtx, t: &Transcript, regions: &[Iv]) -> FRes<SeqComp> {
        let negative = t.negative;
        let r = strand_corrected(&v.ref_allele, negative);
        let a = strand_corrected(alt, negative);
        let rl = r.len() as i64;
        let mut sc = SeqComp { negative, ..Default::default() };
        sc.reference_bases = create_reference_snippet(&v.ref_allele, alt, reference, negative, REFERENCE_WINDOW)?;
        sc.gc_content = calculate_gc_content(&v.ref_allele, &a, reference, GC_CONTENT_WINDOW)?;
        sc.reference_allele = r.clone();
        sc.allele_start = v.start;
        sc.transcript_allele_start = get_transcript_allele_start_position(v, &t.exons, negative)?;
        sc.coding_sequence_allele_start = get_start_position_in_transcript(v.start, v.end, regions, negative);
        let Some(exon_position) = get_overlapping_exon_positions(v, regions) else { return Err(FErr::Fatal("java.lang.NullPointerException: no CDS region overlaps the variant".to_string())) };
        sc.exon_start = exon_position.start;
        sc.exon_end = exon_position.end;
        let cs = sc.coding_sequence_allele_start;
        sc.aligned_coding_sequence_allele_start = get_aligned_position(cs);
        sc.aligned_reference_allele_stop = get_aligned_end_position(cs + rl - 1)?;
        sc.aligned_reference_allele = get_aligned_ref_allele(&sc.reference_bases, REFERENCE_WINDOW, &r, &a, cs, sc.aligned_coding_sequence_allele_start, negative)?;
        sc.alternate_allele = a.clone();
        get_aligned_end_position(cs + a.len() as i64 - 1)?;
        let aligned_ref_allele_start_pos = cs - sc.aligned_coding_sequence_allele_start + 1;
        sc.aligned_alternate_allele = get_alternate_sequence(&sc.aligned_reference_allele, aligned_ref_allele_start_pos, &r, &a)?;
        if let Some(info) = self.tx_map.get(&t.id) {
            // getTranscriptEndPaddingBases
            let transcript_end = regions.last().map(|x| x.end).ok_or_else(|| FErr::Fatal("java.lang.IndexOutOfBoundsException: Index -1 out of bounds for length 0".to_string()))?;
            let bases_to_end = transcript_end - v.start + 1;
            let padding = if v.vc_type() == VcType::Indel && bases_to_end < TRANSCRIPT_END_WINDOW_PADDING_THRESHOLD {
                let n = (rl - a.len() as i64).abs();
                let n_pad = (ceil_div3(n) + 1) * 3;
                reference.bases(transcript_end + 1, transcript_end + n_pad)?
            } else {
                String::new()
            };
            let raw = String::from_utf8(self.tx_fasta.fetch(&info.map_key, info.cds_start, info.cds_end)?).unwrap() + &padding;
            if cs - 1 + rl > raw.len() as i64 {
                return Err(FErr::Tcs("Reference allele runs off end of coding sequence.  Cannot yet handle this case.".to_string()));
            }
            let corrected = format!("{}{}{}", sub(&raw, 0, cs - 1)?, r, sub_from(&raw, cs + rl - 1)?);
            sc.aligned_coding_sequence_reference_allele = get_aligned_coding_sequence_allele(&corrected, sc.aligned_coding_sequence_allele_start, sc.aligned_reference_allele_stop, &r, cs)?;
            sc.aligned_coding_sequence_alternate_allele = get_alternate_sequence(&sc.aligned_coding_sequence_reference_allele, aligned_ref_allele_start_pos, &r, &a)?;
            let mito = matches!(v.contig.as_str(), "MT" | "chrM");
            sc.protein = Some(ProteinChangeInfo::create(&r, &a, cs, sc.aligned_coding_sequence_allele_start, &corrected, negative, mito)?);
            sc.transcript_coding_sequence = Some(corrected);
        }
        Ok(sc)
    }

    fn create_utr_funcotation(&mut self, v: &Var, alt: &str, reference: &mut RefCtx, t: &Transcript, utr: Iv) -> FRes<GencodeFuncotation> {
        let mut f = self.trivial(v, alt, t);
        if let Some(e) = t.exons.iter().find(|e| e.iv.contains(utr.start, utr.end)) {
            f.transcript_exon = Some(e.number);
        }
        f.gc_content = Some(calculate_gc_content(&v.ref_allele, alt, reference, GC_CONTENT_WINDOW)?);
        let negative = t.negative;
        let alt_sc = strand_corrected(alt, negative);
        let bases = create_reference_snippet(&v.ref_allele, alt, reference, negative, REFERENCE_WINDOW)?;
        f.reference_context = Some(if negative { revcomp(&bases) } else { bases.clone() });
        if is_five_prime_utr(utr, t) {
            f.variant_classification = Some(Vc::FivePrimeUtr);
            if let Some(info) = self.tx_map.get(&t.id) {
                let rl = v.ref_allele.len() as i64;
                let extra = if rl < 3 { 3 } else { rl + 1 };
                let utr_len = if info.has_5p_utr { self.tx_fasta.fetch(&info.map_key, info.utr5_start, info.utr5_end + extra)?.len() as i64 } else { 0 };
                let exon_ivs: Vec<Iv> = t.exons.iter().map(|e| e.iv).collect();
                let coding_start = get_start_position_in_transcript(v.start, v.end, &exon_ivs, negative);
                let indel_offset = if rl != alt.len() as i64 { 1 } else { 0 };
                let front = if negative { 0 } else { indel_offset };
                let back = if negative { indel_offset } else { 0 };
                let raw = format!(
                    "{}{}{}",
                    sub(&bases, REFERENCE_WINDOW - NUM_LEADING_BASES_FOR_UTR + front, REFERENCE_WINDOW)?,
                    alt_sc,
                    sub(&bases, REFERENCE_WINDOW + rl, REFERENCE_WINDOW + extra + back)?
                );
                let mut offset = front - NUM_LEADING_BASES_FOR_UTR;
                let mut found = false;
                let mut i = 0usize;
                while i + 3 < raw.len() {
                    if aa::eukaryotic(&raw[i..i + 3]) == Some(aa::METHIONINE) {
                        found = true;
                        offset += i as i64;
                        break;
                    }
                    i += 1;
                }
                if found {
                    f.variant_classification = Some(if is_in_frame_with_end_of_region(coding_start + offset, utr_len) { Vc::DeNovoStartInFrame } else { Vc::DeNovoStartOutFrame });
                }
            } else {
                eprintln!("WARN  GencodeFuncotationFactory - Attempted to process transcript information for transcript WITHOUT sequence data.  Ignoring sequence information for Gencode Transcript ID: {}", t.id);
            }
        } else {
            f.variant_classification = Some(Vc::ThreePrimeUtr);
        }
        Ok(f)
    }

    fn create_intron_funcotation(&mut self, v: &Var, alt: &str, reference: &mut RefCtx, t: &Transcript) -> FRes<GencodeFuncotation> {
        let r_sc = strand_corrected(&v.ref_allele, t.negative);
        let a_sc = strand_corrected(alt, t.negative);
        let mut f = self.trivial(v, alt, t);
        let bases = create_reference_snippet(&v.ref_allele, alt, reference, t.negative, REFERENCE_WINDOW)?;
        f.reference_context = Some(if t.negative { revcomp(&bases) } else { bases });
        f.variant_classification = Some(if t.gene_type == "protein_coding" { Vc::Intron } else { convert_gene_transcript_type_to_variant_classification(&t.gene_type) });
        f.gc_content = Some(calculate_gc_content(&v.ref_allele, alt, reference, GC_CONTENT_WINDOW)?);
        // getExonWithinSpliceSiteWindow
        let changed = get_bases_changed_interval(v, alt)?;
        let w = self.splice_site_window;
        let splice_exon = t.exons.iter().find(|e| {
            let s = adjust_locus_for_insertion(e.iv.start, v, alt, changed);
            let en = adjust_locus_for_insertion(e.iv.end, v, alt, changed);
            let near = |p: i64| changed.start <= p + w && p - w <= changed.end;
            near(s) || near(en)
        });
        if let Some(e) = splice_exon {
            f.variant_classification = Some(Vc::SpliceSite);
            f.secondary_variant_classification = Some(Vc::Intron);
            let adj = if r_sc.len() > a_sc.len() { 1 } else { 0 };
            f.codon_change = Some(create_splice_site_codon_change(v.start, e.number, e.iv.start, e.iv.end, t.negative, adj)?);
        }
        f.cdna_change = Some(create_intronic_cdna_string(v.start, &t.exons, &r_sc, &a_sc));
        Ok(f)
    }

    fn create_igr_funcotation(&self, v: &Var, alt: &str, reference: &mut RefCtx) -> FRes<GencodeFuncotation> {
        let mut f = self.blank();
        f.gc_content = Some(calculate_gc_content(&v.ref_allele, alt, reference, GC_CONTENT_WINDOW)?);
        f.variant_classification = Some(Vc::Igr);
        f.ref_allele = Some(v.ref_allele.clone());
        f.tumor_seq_allele2 = Some(alt.to_string());
        f.start = v.start;
        f.end = v.end;
        f.variant_type = Some(get_variant_type(&v.ref_allele, alt));
        f.chromosome = Some(v.contig.clone());
        f.annotation_transcript = Some(NO_TRANSCRIPT.to_string());
        if !is_symbolic(alt) && alt != SPAN_DEL {
            f.genome_change = Some(get_genome_change_string(v, alt));
        }
        f.ncbi_build = self.ncbi_build.clone();
        f.reference_context = Some(create_reference_snippet(&v.ref_allele, alt, reference, false, REFERENCE_WINDOW)?);
        Ok(f)
    }

    fn create_flank_funcotation(&self, v: &Var, alt: &str, t: &Transcript, reference: &mut RefCtx, flank: Vc) -> FRes<GencodeFuncotation> {
        if is_symbolic(alt) || alt == SPAN_DEL {
            return self.create_funcotation_for_symbolic_alt_allele(v, alt, t, reference, flank);
        }
        let mut f = self.blank();
        f.reference_context = Some(create_reference_snippet(&v.ref_allele, alt, reference, false, REFERENCE_WINDOW)?);
        f.gc_content = Some(calculate_gc_content(&v.ref_allele, alt, reference, GC_CONTENT_WINDOW)?);
        f.hugo_symbol = Some(t.gene_name.clone());
        f.chromosome = Some(v.contig.clone());
        f.start = v.start;
        f.end = v.end;
        f.transcript_strand = Some(if t.negative { "-" } else { "+" });
        f.variant_classification = Some(flank);
        f.variant_type = Some(get_variant_type(&v.ref_allele, alt));
        f.ref_allele = Some(v.ref_allele.clone());
        f.tumor_seq_allele2 = Some(alt.to_string());
        f.genome_change = Some(get_genome_change_string(v, alt));
        f.annotation_transcript = Some(t.id.clone());
        f.ncbi_build = self.ncbi_build.clone();
        f.gene_transcript_type = t.transcript_type.clone();
        Ok(f)
    }

    /// `createFuncotationForSymbolicAltAllele` and `createFuncotationForMaskedBases` (the same fields).
    fn create_funcotation_for_symbolic_alt_allele(&self, v: &Var, alt: &str, t: &Transcript, reference: &mut RefCtx, vc: Vc) -> FRes<GencodeFuncotation> {
        eprintln!("WARN  GencodeFuncotationFactory - Cannot create complete funcotation for variant at {}:{}-{} due to alternate allele: {alt}", v.contig, v.start, v.end);
        let mut f = self.blank();
        f.gc_content = Some(calculate_gc_content(&v.ref_allele, alt, reference, GC_CONTENT_WINDOW)?);
        f.variant_classification = Some(vc);
        f.ref_allele = Some(v.ref_allele.clone());
        f.transcript_strand = Some("+");
        f.tumor_seq_allele2 = Some(alt.to_string());
        f.start = v.start;
        f.end = v.end;
        f.variant_type = Some(get_variant_type(&v.ref_allele, alt));
        f.chromosome = Some(v.contig.clone());
        f.other_transcripts = Some(Vec::new());
        f.annotation_transcript = Some(t.id.clone());
        f.hugo_symbol = Some(t.gene_name.clone());
        f.ncbi_build = self.ncbi_build.clone();
        f.reference_context = Some(create_reference_snippet(&v.ref_allele, &v.ref_allele, reference, false, REFERENCE_WINDOW)?);
        Ok(f)
    }
}

/// `Funcotation` values of the GENCODE funcotations
pub fn boxed(list: Vec<GencodeFuncotation>) -> Vec<Funcotation> {
    list.into_iter().map(|g| Funcotation::Gencode(Box::new(g))).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn positions() {
        assert_eq!(get_aligned_position(1), 1);
        assert_eq!(get_aligned_position(5), 4);
        assert_eq!(get_aligned_position(6), 4);
        assert_eq!(get_aligned_end_position(4).unwrap(), 6);
        assert_eq!(tx_id_without_version("ENST00000263967.3"), "ENST00000263967");
        assert_eq!(tx_id_without_version("ENST00000263967"), "ENST00000263967");
        assert_eq!(get_non_overlapping_alt_allele_base_string("T", "TAC", false), "AC");
        assert_eq!(get_non_overlapping_alt_allele_base_string("TAC", "T", true), "AC");
    }
}

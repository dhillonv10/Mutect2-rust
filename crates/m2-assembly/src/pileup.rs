//! `--pileup-detection`: `PileupDetectionArgumentCollection`, `PileupBasedAlleles.goodAndBadPileupEvents`,
//! `AssemblyResultSet.injectPileupEvents` and `AssemblyBasedCallerUtils.filterPileupHaplotypes` (GATK 4.6.1.0), as
//! `Mutect2Engine.callRegion` uses them.
//!
//! The pileups Java keeps per assembly region (`AssemblyRegion.getAlignmentData()`, filled by the
//! `AssemblyRegionIterator` from its `LocusIteratorByState`) are rebuilt here from the reads of the region: a read
//! contributes an element at every locus of the region's span that one of its `M`/`=`/`X`/`D` cigar elements
//! covers, unless the locus is inside the read's adaptor - exactly the elements the locus iterator emits. Base
//! qualities are read when `callRegion` runs, i.e. after `cleanOverlappingReadPairs`.

use crate::assembler::AssemblyWorkspace;
use crate::given::make_haplotype_with_inserted_event;
use crate::javamath::java_double_compare as double_compare;
use crate::params::AssemblyParams;
use m2_core::haplotype::{would_be_symbolic_allele, Event, EventMap, Haplotype};
use m2_core::read_utils::is_base_inside_adaptor;
use m2_core::types::{flag, CigarOp, Loc, Read};
use std::cmp::Ordering;
use std::collections::HashSet;

/// What `PileupBasedAlleles.isBadPileupRead` / `isBadAssemblyRead` need to know about a read beyond `m2_core::Read`:
/// `(NM tag, has an SA tag)`.
pub type ReadTagLookup = fn(&Read) -> (Option<i32>, bool);

/// `PileupDetectionArgumentCollection` (the arguments Mutect2 reaches); `Default` = the GATK defaults.
#[derive(Clone, Debug)]
pub struct PileupDetectionArgs {
    /// `--pileup-detection`
    pub use_pileup_detection: bool,
    /// `--pileup-detection-enable-indel-pileup-calling`
    pub detect_indels: bool,
    /// `--pileup-detection-snp-alt-threshold` (0.1)
    pub snp_threshold: f64,
    /// `--pileup-detection-indel-alt-threshold` (0.1)
    pub indel_threshold: f64,
    /// `--pileup-detection-absolute-alt-depth` (0)
    pub pileup_absolute_depth: f64,
    /// `--pileup-detection-snp-adjacent-to-assembled-indel-range` (5)
    pub snp_adjacent_to_assembly_indel: i32,
    /// `--pileup-detection-snp-basequality-filter` (12)
    pub quality_for_snps_in_pileup_detection: i32,
    /// `--num-artificial-haplotypes-to-add-per-allele` (5)
    pub num_haplotypes_to_iterate: usize,
    /// `--artifical-haplotype-filtering-kmer-size` (10)
    pub filtering_kmer_size: usize,
    /// `--pileup-detection-bad-read-tolerance` (0.0 = no bad read filtering)
    pub bad_read_threshold: f64,
    /// `--pileup-detection-proper-pair-read-badness` (true)
    pub bad_read_proper_pair: bool,
    /// `--pileup-detection-edit-distance-read-badness-threshold` (0.08)
    pub bad_read_edit_distance: f64,
    /// `--pileup-detection-chimeric-read-badness` (true)
    pub bad_read_secondary_or_supplementary: bool,
    /// `--pileup-detection-template-mean-badness-threshold` (0.0)
    pub template_length_mean: f64,
    /// `--pileup-detection-template-std-badness-threshold` (0.0)
    pub template_length_std: f64,
    /// `--pileup-detection-active-region-phred-threshold` (0.0). The activity score it is compared with is only
    /// set by HaplotypeCaller (`ActivityProfileState.setOriginalActiveProb`); in Mutect2 it is 0 at every locus,
    /// so a positive threshold skips every locus: no pileup event is found.
    pub active_region_phred_threshold: f64,
    /// NM / SA tags of a read; required when `bad_read_threshold > 0`
    pub read_tags: Option<ReadTagLookup>,
}

impl Default for PileupDetectionArgs {
    fn default() -> Self {
        PileupDetectionArgs {
            use_pileup_detection: false, detect_indels: false, snp_threshold: 0.1, indel_threshold: 0.1, pileup_absolute_depth: 0.0,
            snp_adjacent_to_assembly_indel: 5, quality_for_snps_in_pileup_detection: 12, num_haplotypes_to_iterate: 5, filtering_kmer_size: 10,
            active_region_phred_threshold: 0.0, bad_read_threshold: 0.0, bad_read_proper_pair: true, bad_read_edit_distance: 0.08, bad_read_secondary_or_supplementary: true,
            template_length_mean: 0.0, template_length_std: 0.0, read_tags: None,
        }
    }
}

// ---- java.util.HashMap / HashSet iteration order ----

/// Iteration order of a `java.util.HashMap` / `HashSet` created with the default capacity into which keys with the
/// given `hashCode()`s were inserted in order (distinct keys, no tree bins): indices into `hashes`.
pub fn java_hash_order(hashes: &[i32]) -> Vec<usize> {
    let mut cap = 16usize;
    while hashes.len() as f64 > cap as f64 * 0.75 { cap *= 2; }
    let mut order: Vec<usize> = (0..hashes.len()).collect();
    order.sort_by_key(|&i| { let h = hashes[i] as u32; ((h ^ (h >> 16)) as usize) & (cap - 1) }); // stable
    order
}

/// htsjdk `SimpleAllele.hashCode()`: `Arrays.hashCode(bases) * 31 + Boolean.hashCode(isRef)`
fn allele_hash(bases: &[u8], is_ref: bool) -> i32 {
    let mut h: i32 = 1;
    for &b in bases { h = h.wrapping_mul(31).wrapping_add(b as i8 as i32); }
    h.wrapping_mul(31).wrapping_add(if is_ref { 1231 } else { 1237 })
}

/// `Event.hashCode()`: `new HashCodeBuilder().append(start).append(refAllele).append(altAllele).hashCode()`
pub fn event_hash(e: &Event) -> i32 {
    let mut t: i32 = 17;
    t = t.wrapping_mul(37).wrapping_add(e.start as i32);
    t = t.wrapping_mul(37).wrapping_add(allele_hash(&e.ref_allele, true));
    t.wrapping_mul(37).wrapping_add(allele_hash(&e.alt_allele, false))
}

fn string_hash(s: &[u8]) -> i32 {
    let mut h: i32 = 0;
    for &b in s { h = h.wrapping_mul(31).wrapping_add(b as i32); }
    h
}

// ---- PileupBasedAlleles ----

#[derive(Default, Clone)]
struct LocusCounts {
    /// `alignmentContext.size()`
    depth: i32,
    /// elements with a quality below `minBaseQualityScore`
    low_qual: i32,
    /// alt base -> [support, bad reads], in first-seen order
    snps: Vec<(u8, [i32; 2])>,
    /// inserted bases -> counts
    insertions: Vec<(Vec<u8>, [i32; 2])>,
    /// deletion length -> counts
    deletions: Vec<(u32, [i32; 2])>,
}

fn increment<K: PartialEq>(counts: &mut Vec<(K, [i32; 2])>, key: K, bad: bool) {
    let i = match counts.iter().position(|c| c.0 == key) { Some(i) => i, None => { counts.push((key, [0, 0])); counts.len() - 1 } };
    counts[i].1[0] += 1;
    counts[i].1[1] += bad as i32;
}

/// The value of the `MZ` tag `PileupBasedAlleles.addMismatchPercentageToRead` gives a read.
fn mismatch_percentage(read: &Read, nm_tag: Option<i32>, reference: &[u8]) -> i32 {
    let indels: i32 = read.cigar.iter().filter(|e| matches!(e.op, CigarOp::I | CigarOp::D)).map(|e| e.len as i32).sum();
    let nm = nm_tag.unwrap_or_else(|| {
        // SequenceUtil.calculateSamNmTag: mismatches over the alignment blocks + inserted and deleted bases
        let (mut mismatches, mut read_i, mut ref_i) = (0i32, 0usize, (read.start - 1) as usize);
        for e in &read.cigar {
            let n = e.len as usize;
            match e.op {
                CigarOp::M | CigarOp::Eq | CigarOp::X => {
                    for k in 0..n {
                        let (rb, fb) = (read.bases.get(read_i + k).copied().unwrap_or(b'N'), reference.get(ref_i + k).copied().unwrap_or(b'N'));
                        if !rb.eq_ignore_ascii_case(&fb) { mismatches += 1; }
                    }
                    read_i += n; ref_i += n;
                }
                CigarOp::I | CigarOp::S => read_i += n,
                CigarOp::D | CigarOp::N => ref_i += n,
                _ => {}
            }
        }
        mismatches + indels
    });
    let adjusted = nm - indels;
    let aligned: i32 = read.cigar.iter().filter(|e| matches!(e.op, CigarOp::M | CigarOp::Eq | CigarOp::X)).map(|e| e.len as i32).sum();
    // (int) (1000.0 * adjustedNMScore / alignedLength): Java's double -> int conversion saturates, NaN -> 0
    (1000.0 * adjusted as f64 / aligned as f64) as i32
}

/// `PileupBasedAlleles.isBadPileupRead(read, args, header)`
fn is_bad_pileup_read(read: &Read, args: &PileupDetectionArgs, reference: &[u8]) -> bool {
    if args.bad_read_threshold <= 0.0 { return false; }
    let (nm, has_sa) = args.read_tags.map(|f| f(read)).unwrap_or((None, false));
    if args.bad_read_proper_pair && !(read.is_paired() && read.flags & flag::PROPER_PAIR != 0) { return true; }
    if args.bad_read_secondary_or_supplementary && (read.is_secondary() || has_sa) { return true; }
    if mismatch_percentage(read, nm, reference) as f64 / 1000.0 > args.bad_read_edit_distance { return true; }
    if args.template_length_std > 0.0 && args.template_length_mean > 0.0 {
        let template_length = read.tlen as f64;
        // this is an illumina magic number
        if template_length < args.template_length_mean - 2.25 * args.template_length_std || template_length > args.template_length_mean + 2.25 * args.template_length_std { return true; }
    }
    false
}

/// `PileupBasedAlleles.goodAndBadPileupEvents(region.getAlignmentData(), args, header, minBaseQualityScore)`: the
/// good events, in the iteration order of Java's `HashSet<Event>`. (The bad events only feed
/// `AssemblyResultSet.removeHaplotypesWithBadAlleles`, which is without effect in Mutect2: it runs on freshly
/// trimmed haplotypes, which have no event map yet.)
///
/// * `reads`: the reads of the region after `cleanOverlappingReadPairs` (before `removeUnmarkedDuplicates`);
/// * `span`: the region's (unpadded) span; `reference`: the whole contig, upper case.
pub fn good_pileup_events(reads: &[Read], span: Loc, reference: &[u8], args: &PileupDetectionArgs, min_base_quality_score: u8) -> Vec<Event> {
    if !args.use_pileup_detection { return Vec::new(); }
    // `activeRegionPhredThreshold > 0.0 && getActivityScore() < activeRegionPhredThreshold`: true at every locus (the
    // score is 0 in Mutect2), and the exception for the base before a deletion needs a score above the threshold
    if args.active_region_phred_threshold > 0.0 { return Vec::new(); }
    let n = (span.end - span.start + 1).max(0) as usize;
    let mut loci: Vec<LocusCounts> = vec![LocusCounts::default(); n];
    for read in reads {
        if read.tid != span.tid || read.start > span.end || read.cigar.is_empty() { continue; }
        let mut bad: Option<bool> = None;
        let mut pos = read.start;
        let mut offset: i64 = 0; // read offset of the next base
        for (ci, e) in read.cigar.iter().enumerate() {
            let len = e.len as i64;
            match e.op {
                CigarOp::M | CigarOp::Eq | CigarOp::X | CigarOp::D => {
                    let is_deletion = e.op == CigarOp::D;
                    let (from, to) = (pos.max(span.start), (pos + len - 1).min(span.end));
                    let mut p = from;
                    while p <= to {
                        let k = p - pos; // offset in the cigar element
                        p += 1;
                        let locus_pos = p - 1;
                        if is_base_inside_adaptor(read, locus_pos) { continue; }
                        let locus = &mut loci[(locus_pos - span.start) as usize];
                        // PileupElement.getOffset(): for a deletion, the offset of the last base before it
                        let off = if is_deletion { offset - 1 } else { offset + k };
                        let (base, qual) = if is_deletion { (b'D', 16u8) } else { (read.bases[off as usize], read.quals.get(off as usize).copied().unwrap_or(0)) };
                        locus.depth += 1;
                        // subtract out low quality bases to mimic the reading active region determination
                        if qual < min_base_quality_score { locus.low_qual += 1; }
                        let ref_base = reference[(locus_pos - 1) as usize];
                        let snp_found = ref_base != base && base != b'D' && qual as i32 > args.quality_for_snps_in_pileup_detection;
                        let at_end = k == len - 1;
                        // isBeforeInsertion(): the cigar element right after the current one is an insertion
                        let insertion_found = args.detect_indels && at_end && read.cigar.get(ci + 1).map(|x| x.op) == Some(CigarOp::I);
                        // isBeforeDeletionStart(): not a deletion, and the next on-genome element is a deletion
                        let next_on_genome = read.cigar[ci + 1..].iter().find(|x| matches!(x.op, CigarOp::M | CigarOp::Eq | CigarOp::X | CigarOp::D));
                        let before_deletion = !is_deletion && at_end && next_on_genome.map(|x| x.op) == Some(CigarOp::D);
                        let deletion_found = args.detect_indels && before_deletion;
                        if snp_found || insertion_found || deletion_found {
                            let bad_pileup = *bad.get_or_insert_with(|| is_bad_pileup_read(read, args, reference));
                            if snp_found { increment(&mut locus.snps, base, bad_pileup); }
                            // getBasesOfImmediatelyFollowingInsertion() is null when the element is also right before a
                            // deletion (M I D): Java then fails on the allele "<ref>null"; such an insertion is skipped here
                            if insertion_found && !before_deletion {
                                let ins = &read.cigar[ci + 1];
                                let from = (off + 1) as usize;
                                increment(&mut locus.insertions, read.bases[from..from + ins.len as usize].to_vec(), bad_pileup);
                            }
                            if deletion_found { increment(&mut locus.deletions, next_on_genome.unwrap().len, bad_pileup); }
                        }
                    }
                    pos += len;
                    if !is_deletion { offset += len; }
                }
                CigarOp::N => pos += len,
                CigarOp::I | CigarOp::S => offset += len,
                CigarOp::H | CigarOp::P => {}
            }
            if pos > span.end { break; }
        }
    }

    // goodEvents (a HashSet<Event>): insertion order, then Java's iteration order
    let mut good: Vec<Event> = Vec::new();
    for (i, locus) in loci.iter().enumerate() {
        let start = span.start + i as i64;
        let ref_base = reference[(start - 1) as usize];
        let pileup_depth = locus.depth - locus.low_qual;
        let mut events_and_counts: Vec<(Event, [i32; 2])> = Vec::new();
        // the three count maps are HashMaps (keys: Byte, String, Integer), collected into HashMaps keyed by Event
        let mut add_map = |events: Vec<(Event, [i32; 2])>, key_hashes: Vec<i32>| {
            let by_key: Vec<&(Event, [i32; 2])> = java_hash_order(&key_hashes).into_iter().map(|j| &events[j]).collect();
            let hashes: Vec<i32> = by_key.iter().map(|x| event_hash(&x.0)).collect();
            for j in java_hash_order(&hashes) { events_and_counts.push(by_key[j].clone()); }
        };
        add_map(locus.snps.iter().map(|(b, c)| (Event::new(span.tid, start, &[ref_base], &[*b]), *c)).collect(), locus.snps.iter().map(|x| x.0 as i8 as i32).collect());
        add_map(locus.insertions.iter().map(|(ins, c)| { let mut alt = vec![ref_base]; alt.extend_from_slice(ins); (Event::new(span.tid, start, &[ref_base], &alt), *c) }).collect(),
                locus.insertions.iter().map(|x| string_hash(&x.0)).collect());
        add_map(locus.deletions.iter().filter(|(len, _)| (start + *len as i64) as usize <= reference.len())
                    .map(|(len, c)| (Event::new(span.tid, start, &reference[(start - 1) as usize..(start + *len as i64) as usize], &[ref_base]), *c)).collect(),
                locus.deletions.iter().filter(|(len, _)| (start + *len as i64) as usize <= reference.len()).map(|x| x.0 as i32).collect());
        for (event, counts) in events_and_counts {
            // passesPileupFilters
            let (support, bad_reads) = (counts[0] as f64, counts[1] as f64);
            let threshold = if event.is_indel() { args.indel_threshold } else { args.snp_threshold };
            if support / pileup_depth as f64 > threshold && pileup_depth as f64 >= args.pileup_absolute_depth
                && (args.bad_read_threshold <= 0.0 || bad_reads / support <= args.bad_read_threshold) && !good.contains(&event) {
                good.push(event);
            }
        }
    }
    let hashes: Vec<i32> = good.iter().map(event_hash).collect();
    java_hash_order(&hashes).into_iter().map(|i| good[i].clone()).collect()
}

/// `AssemblyResultSet.isSymbolic(allele)`
fn is_symbolic(alt: &[u8]) -> bool { alt == b"." || alt == b"*" || would_be_symbolic_allele(alt) }

/// htsjdk `Allele.compareTo` on haplotypes: reference first, then the base strings
fn allele_compare(a: &Haplotype, b: &Haplotype) -> Ordering {
    b.is_ref.cmp(&a.is_ref).then_with(|| a.bases.cmp(&b.bases))
}

/// `AssemblyResultSet.injectPileupEvents(region, argumentCollection, aligner, goodPileupEvents)` on the trimmed
/// haplotype list. `hard_clipped_pileup_reads` = `region.getHardClippedPileupReads()`. Returns false when there was
/// nothing to do (Java's early return, which leaves `variationPresent` untouched).
pub fn inject_pileup_events(haplotypes: &mut Vec<Haplotype>, good_pileup_events: &[Event], hard_clipped_pileup_reads: &[Read], full_reference_with_padding: &[u8],
                            padded_reference_loc: Loc, params: &AssemblyParams, ws: &mut AssemblyWorkspace) -> bool {
    if good_pileup_events.is_empty() { return false; }
    let args = &params.pileup;
    let ref_haplotype = haplotypes.iter().find(|h| h.is_ref).expect("reference haplotype").clone();
    // getVariationEvents(maxMnpDistance): every haplotype has its event map here
    EventMap::build_event_maps_for_haplotypes(haplotypes.iter_mut(), full_reference_with_padding, padded_reference_loc, params.max_mnp_distance);
    let assembled_events: Vec<Event> = haplotypes.iter().flat_map(|h| h.event_map.as_ref().expect("event map").get_events().cloned()).collect();

    // sorted(comparingInt(hap -> hap.isReference() ? 1 : 0).thenComparingDouble(Haplotype::getScore).reversed()).limit(5),
    // collected into a TreeSet<Haplotype>
    let mut order: Vec<usize> = (0..haplotypes.len()).collect();
    order.sort_by(|&a, &b| {
        let (ha, hb) = (&haplotypes[a], &haplotypes[b]);
        ha.is_ref.cmp(&hb.is_ref).then_with(|| double_compare(ha.score, hb.score)).reverse()
    });
    order.truncate(crate::given::NUM_HAPLOTYPES_TO_INJECT_FORCE_CALLING_ALLELES_INTO);
    let mut base_haplotypes: Vec<Haplotype> = Vec::new();
    let tree_add = |set: &mut Vec<Haplotype>, h: Haplotype| {
        if let Err(at) = set.binary_search_by(|x| allele_compare(x, &h)) { set.insert(at, h); }
    };
    for &i in &order { tree_add(&mut base_haplotypes, haplotypes[i].clone()); }

    // AssemblyBasedCallerUtils.getKmerReadCounts(region.getHardClippedPileupReads(), filteringKmerSize): only
    // "count > 0" is ever asked
    let k = args.filtering_kmer_size;
    let mut read_kmers: HashSet<&[u8]> = HashSet::new();
    if k > 0 {
        for r in hard_clipped_pileup_reads { for w in r.bases.windows(k) { read_kmers.insert(w); } }
    }

    // goodPileupEvents.stream().sorted(Comparator.comparingInt(Event::getStart)): stable
    let mut events: Vec<&Event> = good_pileup_events.iter().collect();
    events.sort_by_key(|e| e.start);
    for event in events {
        // skip SNPs that are too close to assembled indels
        let d = args.snp_adjacent_to_assembly_indel as i64;
        if !event.is_indel() && assembled_events.iter().any(|indel| indel.is_indel() && event.start <= indel.stop + d && indel.start - d <= event.stop) { continue; }
        if assembled_events.iter().any(|e| e == event) || is_symbolic(&event.alt_allele) { continue; }

        // LinkedHashSet<Haplotype>
        let mut new_pileup_haplotypes: Vec<Haplotype> = Vec::new();
        for base in &base_haplotypes {
            if let Some(inserted) = make_haplotype_with_inserted_event(base, &ref_haplotype, event, params, ws) {
                if !new_pileup_haplotypes.iter().any(|h| *h == inserted) { new_pileup_haplotypes.push(inserted); }
            }
        }
        // AssemblyBasedCallerUtils.filterPileupHaplotypes(newPileupHaplotypes, kmerReadCounts, numHaplotypesToIterate, filteringKmerSize)
        let num = args.num_haplotypes_to_iterate;
        let refactored: Vec<Haplotype> = if new_pileup_haplotypes.len() <= num { new_pileup_haplotypes } else {
            // score = number of distinct kmers of the haplotype that appear in any read
            let scores: Vec<i64> = new_pileup_haplotypes.iter().map(|h| {
                if k == 0 || h.bases.len() < k { return 0; }
                let distinct: HashSet<&[u8]> = h.bases.windows(k).collect();
                distinct.iter().filter(|w| read_kmers.contains(*w)).count() as i64
            }).collect();
            let mut sorted_scores = scores.clone();
            sorted_scores.sort_by(|a, b| b.cmp(a));
            // (Java throws NoSuchElementException for numPileupHaplotypes == 0)
            let minimum_passing_score = sorted_scores[num.max(1) - 1];
            let mut idx: Vec<usize> = (0..new_pileup_haplotypes.len()).filter(|&i| scores[i] >= minimum_passing_score).collect();
            idx.sort_by(|&a, &b| scores[b].cmp(&scores[a]).then_with(|| new_pileup_haplotypes[a].bases.cmp(&new_pileup_haplotypes[b].bases)));
            idx.truncate(num);
            idx.into_iter().map(|i| new_pileup_haplotypes[i].clone()).collect()
        };
        for h in refactored { tree_add(&mut base_haplotypes, h); }
    }
    // baseHaplotypes.forEach(this::add)
    for h in base_haplotypes { if !haplotypes.iter().any(|x| *x == h) { haplotypes.push(h); } }
    // regenerateVariationEvents(maxMnpDistance): the callers of this port rebuild the event maps where needed
    for h in haplotypes.iter_mut() { h.event_map = None; }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn event_hash_matches_java() {
        // new Event("20", 1000, Allele.create("A", true), Allele.create("C")).hashCode() with htsjdk 4.1.3 /
        // commons-lang3 HashCodeBuilder: computed by hand from the definitions
        let e = Event::new(0, 1000, b"A", b"C");
        let a = (31 + 65) * 31 + 1231;
        let c = (31 + 67) * 31 + 1237;
        assert_eq!(event_hash(&e), ((17 * 37 + 1000) * 37 + a) * 37 + c);
    }

    #[test]
    fn hash_order_is_by_bucket_then_insertion() {
        assert_eq!(java_hash_order(&[17, 1, 33, 2]), vec![0, 1, 2, 3]);
        assert_eq!(java_hash_order(&[5, 4, 21, 3]), vec![3, 1, 0, 2]);
    }
}

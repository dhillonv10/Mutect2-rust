//! Port of GATK `utils/haplotype/{Haplotype,Event,EventMap}.java` (4.6.1.0).
//!
//! Alleles are plain `Vec<u8>` (upper-cased on construction like htsjdk `Allele.create`); contigs are `tid`s.
//!
//! Equality / ordering semantics kept from Java:
//! * `Haplotype`: `==` compares `uniqueness_value`, `is_ref` and bases (Java `Haplotype.equals`); `Hash` hashes the
//!   bases only (Java `hashCode() = Arrays.hashCode(bases)`, available verbatim as `java_hash_code`).
//!   `Haplotype::size_and_base_order` is `Haplotype.SIZE_AND_BASE_ORDER`.
//! * `Event`: `==`/`Hash` use start, ref allele and alt allele only (NOT the contig, NOT the attributes), as in
//!   `Event.equals`. Java `Event` has no natural order; `haplotype_event_comparator` ports
//!   `AssemblyResultSet.HAPLOTYPE_EVENT_COMPARATOR` (start, ref length, alt allele bases).
//! * `EventMap`: a `TreeMap<Integer, Event>` keyed by event start => `BTreeMap<i64, Event>`; iteration is by start.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::hash::{Hash, Hasher};

use crate::alignment::{get_bases_covering_ref_interval, trim_cigar_by_reference};
use crate::cigar::CigarBuilder;
use crate::read_utils::{get_read_index_for_reference_coordinate, is_all_regular_bases, is_regular_base, READ_INDEX_NOT_FOUND};
use crate::types::{cigar_read_len, cigar_to_string, Cigar, CigarElement, CigarOp, Loc};

/// `AssemblyBasedCallerUtils.EXT_COLLAPSED_TAG`
pub const EXT_COLLAPSED_TAG: &str = "XC";

/// GATK `Haplotype` (an `Allele` with a cigar against the reference window, a location, a score ...).
#[derive(Clone, Debug)]
pub struct Haplotype {
    /// upper-case bases (htsjdk `SimpleAllele` upper-cases on construction)
    pub bases: Vec<u8>,
    pub is_ref: bool,
    /// `genomeLocation`
    pub genome_location: Option<Loc>,
    /// `eventMap` (set by `EventMap::build_event_maps_for_haplotypes`)
    pub event_map: Option<EventMap>,
    /// `cigar`; assign through `set_cigar` to get the Java normalisation (`CigarBuilder(false)`).
    pub cigar: Option<Cigar>,
    /// offset into the reference bases array of the assembly window (NOT a genomic position)
    pub alignment_start_hap_wrt_ref: i32,
    /// `score` (NaN until set)
    pub score: f64,
    pub is_collapsed: bool,
    pub uniqueness_value: i32,
    pub kmer_size: i32,
}

impl PartialEq for Haplotype {
    fn eq(&self, o: &Self) -> bool { self.uniqueness_value == o.uniqueness_value && self.is_ref == o.is_ref && self.bases == o.bases }
}
impl Eq for Haplotype {}
impl Hash for Haplotype { fn hash<H: Hasher>(&self, state: &mut H) { self.bases.hash(state) } }

impl Haplotype {
    /// `new Haplotype(bases, isRef)`. Bases are upper-cased; like htsjdk only A/C/G/T/N are acceptable
    /// (Java throws otherwise; here a `debug_assert`).
    pub fn new(bases: &[u8], is_ref: bool) -> Self {
        let bases = bases.to_ascii_uppercase();
        // htsjdk SimpleAllele throws for an empty ("null") allele
        assert!(!bases.is_empty(), "Null alleles are not supported");
        debug_assert!(bases.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'N')), "Unexpected base in allele bases");
        Haplotype { bases, is_ref, genome_location: None, event_map: None, cigar: None, alignment_start_hap_wrt_ref: 0, score: f64::NAN, is_collapsed: false, uniqueness_value: 0, kmer_size: 0 }
    }
    /// `new Haplotype(bases, isRef, alignmentStartHapwrtRef, cigar)` (cigar normalised by `set_cigar`)
    pub fn with_cigar(bases: &[u8], is_ref: bool, alignment_start_hap_wrt_ref: i32, cigar: &[CigarElement]) -> Self {
        let mut h = Self::new(bases, is_ref);
        h.alignment_start_hap_wrt_ref = alignment_start_hap_wrt_ref;
        h.set_cigar(cigar);
        h
    }
    /// `new Haplotype(bases, isRef, loc, cigar)` (cigar stored as given, NOT normalised - as in Java)
    pub fn with_loc_and_cigar(bases: &[u8], is_ref: bool, loc: Loc, cigar: &[CigarElement]) -> Self {
        let mut h = Self::new(bases, is_ref);
        h.cigar = Some(cigar.to_vec());
        h.genome_location = Some(loc);
        h
    }
    /// `new Haplotype(bases, loc)`
    pub fn with_loc(bases: &[u8], loc: Loc) -> Self {
        let mut h = Self::new(bases, false);
        h.genome_location = Some(loc);
        h
    }

    #[inline] pub fn len(&self) -> usize { self.bases.len() }
    #[inline] pub fn is_empty(&self) -> bool { self.bases.is_empty() }
    /// `getStart()` (genome location start; panics if no location)
    pub fn get_start(&self) -> i64 { self.genome_location.expect("haplotype has no genome location").start }
    /// `getEnd()`
    pub fn get_end(&self) -> i64 { self.genome_location.expect("haplotype has no genome location").end }

    /// Java `Haplotype.hashCode()` = `Arrays.hashCode(byte[])` (value of the bamout `HC` tag).
    pub fn java_hash_code(&self) -> i32 {
        let mut h: i32 = 1;
        for &b in &self.bases { h = h.wrapping_mul(31).wrapping_add(b as i8 as i32); }
        h
    }

    /// `Haplotype.SIZE_AND_BASE_ORDER`: by length, then by base string.
    pub fn size_and_base_order(a: &Haplotype, b: &Haplotype) -> Ordering {
        a.bases.len().cmp(&b.bases.len()).then_with(|| a.bases.cmp(&b.bases))
    }

    /// `setCigar`: normalises through `CigarBuilder(false)` (merge neighbours, keep terminal deletions) and checks
    /// that the cigar read length equals the haplotype length.
    pub fn set_cigar(&mut self, cigar: &[CigarElement]) {
        let c = CigarBuilder::new(false).add_all(cigar).make();
        assert!(cigar_read_len(&c) == self.bases.len(), "Read length {} not equal to the read length of the cigar {} {}", self.bases.len(), cigar_read_len(cigar), cigar_to_string(&c));
        self.cigar = Some(c);
    }

    /// `getConsolidatedPaddedCigar(padSize)`: cigar + `padSize`M through a default `CigarBuilder`.
    pub fn get_consolidated_padded_cigar(&self, pad_size: u32) -> Cigar {
        CigarBuilder::new(true).add_all(self.cigar.as_ref().expect("haplotype has no cigar")).add(CigarElement::new(pad_size, CigarOp::M)).make()
    }

    /// `trim(loc)` == `trim(loc, false)`
    pub fn trim(&self, loc: Loc) -> Option<Haplotype> { self.trim_ignore_ref_state(loc, false) }

    /// `Haplotype.trim(loc, ignoreRefState)`: new haplotype covering only `loc` (which must be contained in this
    /// haplotype's location). `None` if the trimmed span starts/ends in a deletion, has no bases, or is all
    /// insertion. Score and kmer size are carried over; event map and uniqueness value are not.
    pub fn trim_ignore_ref_state(&self, loc: Loc, ignore_ref_state: bool) -> Option<Haplotype> {
        let my_loc = self.genome_location.expect("Cannot trim a Haplotype without containing GenomeLoc");
        assert!(my_loc.contains(&loc), "Can only trim a Haplotype to a containing span.  My loc is {my_loc} but wanted trim to {loc}");
        let cigar = self.cigar.as_ref().expect("Cannot trim haplotype without a cigar");

        let new_start = (loc.start - my_loc.start) as i32;
        let new_stop = new_start + (loc.end - loc.start) as i32;

        // note: the following returns null if the bases covering the ref interval start or end in a deletion.
        let new_bases = get_bases_covering_ref_interval(new_start, new_stop, &self.bases, 0, cigar)?;
        if new_bases.is_empty() { return None; }

        // trimCigarByReference keeps leading/trailing insertions (zero ref-length elements at the boundary) that
        // getBasesCoveringRefInterval drops; remove them manually. Leading/trailing deletions are kept.
        let new_cigar = trim_cigar_by_reference(cigar, new_start, new_stop).cigar;
        let leading_insertion = !new_cigar[0].op.consumes_ref();
        let trailing_insertion = !new_cigar[new_cigar.len() - 1].op.consumes_ref();
        let first_index_to_keep_inclusive = if leading_insertion { 1 } else { 0 };
        let last_index_to_keep_exclusive = new_cigar.len() as i64 - if trailing_insertion { 1 } else { 0 };
        if last_index_to_keep_exclusive <= first_index_to_keep_inclusive as i64 { return None; }
        let trimmed_cigar = if !(leading_insertion || trailing_insertion) { new_cigar } else {
            CigarBuilder::new(false).add_all(&new_cigar[first_index_to_keep_inclusive..last_index_to_keep_exclusive as usize]).make()
        };

        let mut ret = Haplotype::new(&new_bases, if ignore_ref_state { false } else { self.is_ref });
        ret.set_cigar(&trimmed_cigar);
        ret.genome_location = Some(loc);
        ret.score = self.score;
        ret.kmer_size = self.kmer_size;
        ret.alignment_start_hap_wrt_ref = new_start + self.alignment_start_hap_wrt_ref;
        Some(ret)
    }

    /// `Haplotype.insertAllele(refAllele, altAllele, insertLocation)`: new haplotype with `ref_allele` at genomic
    /// position `insert_location` replaced by `alt_allele`; `None` when it cannot be inserted.
    pub fn insert_allele(&self, ref_allele: &[u8], alt_allele: &[u8], insert_location: i64) -> Option<Haplotype> {
        let my = &self.bases;
        // special case for zeroth base deletion: the common base is "outside" of the contig
        if ref_allele.len() > alt_allele.len() && insert_location == self.get_start() - 1 {
            let del_size = ref_allele.len() - alt_allele.len();
            if del_size > my.len() { return None; }
            return Some(Haplotype::new(&my[del_size..], false));
        }
        let (idx, op) = get_read_index_for_reference_coordinate(self.get_start(), self.cigar.as_ref().expect("haplotype has no cigar"), insert_location);
        // can't insert outside the haplotype or into a deletion
        if idx == READ_INDEX_NOT_FOUND || !op.map(|o| o.consumes_read()).unwrap_or(false) { return None; }
        let idx = idx as usize;
        // can't insert if we don't have any sequence after the inserted alt allele to span the new variant
        if idx + ref_allele.len() > my.len() { return None; }
        let mut nb = Vec::with_capacity(my.len() + alt_allele.len());
        nb.extend_from_slice(&my[..idx]);
        nb.extend_from_slice(alt_allele);
        nb.extend_from_slice(&my[idx + ref_allele.len()..]);
        Some(Haplotype::new(&nb, false))
    }
}

/// htsjdk `Allele.wouldBeSymbolicAllele` (`<...>`, breakends).
pub fn would_be_symbolic_allele(bases: &[u8]) -> bool {
    if bases.len() <= 1 { return false; }
    bases[0] == b'<' || bases[bases.len() - 1] == b'>' || bases.contains(&b'[') || bases.contains(&b']')
        || bases[0] == b'.' || bases[bases.len() - 1] == b'.'
}

/// GATK `Event`: a biallelic variant in minimal (right-trimmed) representation.
#[derive(Clone, Debug)]
pub struct Event {
    pub tid: i32,
    /// 1-based start
    pub start: i64,
    /// `start + ref_allele.len() - 1`
    pub stop: i64,
    pub ref_allele: Vec<u8>,
    pub alt_allele: Vec<u8>,
    /// `attributesForVariantContext` (None until an attribute is set; ignored by `==` and `Hash`)
    pub attributes: Option<BTreeMap<String, String>>,
}

impl PartialEq for Event {
    fn eq(&self, o: &Self) -> bool { self.start == o.start && self.ref_allele == o.ref_allele && self.alt_allele == o.alt_allele }
}
impl Eq for Event {}
impl Hash for Event {
    fn hash<H: Hasher>(&self, state: &mut H) { self.start.hash(state); self.ref_allele.hash(state); self.alt_allele.hash(state); }
}

impl Event {
    /// `new Event(contig, start, ref, alt)`: alleles are upper-cased and right-trimmed to the minimal
    /// representation (`makeMinimalRepresentation`); panics if ref and alt are identical multi-base alleles.
    pub fn new(tid: i32, start: i64, ref_allele: &[u8], alt_allele: &[u8]) -> Self {
        let symbolic = would_be_symbolic_allele(alt_allele);
        let mut r = ref_allele.to_ascii_uppercase();
        let mut a = if symbolic { alt_allele.to_vec() } else { alt_allele.to_ascii_uppercase() };
        let different_last_base = r.is_empty() || a.is_empty() || r[r.len() - 1] != a[a.len() - 1];
        if !(r.len() == 1 || a.len() == 1 || different_last_base) {
            assert!(r != a, "ref and alt alleles are identical");
            let min_len = r.len().min(a.len());
            let mut overlap = 0;
            while overlap < min_len && r[r.len() - 1 - overlap] == a[a.len() - 1 - overlap] { overlap += 1; }
            r.truncate(r.len() - overlap);
            a.truncate(a.len() - overlap);
        }
        // htsjdk Allele.create throws for an empty ("null") allele
        assert!(!r.is_empty() && !a.is_empty(), "Null alleles are not supported");
        let stop = start + r.len() as i64 - 1;
        Event { tid, start, stop, ref_allele: r, alt_allele: a, attributes: None }
    }
    #[inline] pub fn get_start(&self) -> i64 { self.start }
    #[inline] pub fn get_end(&self) -> i64 { self.stop }
    pub fn loc(&self) -> Loc { Loc::new(self.tid, self.start, self.stop) }
    pub fn is_snp(&self) -> bool { self.ref_allele.len() == 1 && self.alt_allele.len() == 1 }
    pub fn is_indel(&self) -> bool { self.ref_allele.len() != self.alt_allele.len() && !would_be_symbolic_allele(&self.alt_allele) }
    pub fn is_simple_insertion(&self) -> bool { self.ref_allele.len() == 1 && self.alt_allele.len() > 1 }
    pub fn is_simple_deletion(&self) -> bool { self.ref_allele.len() > 1 && self.alt_allele.len() == 1 }
    pub fn is_mnp(&self) -> bool { self.ref_allele.len() > 1 && self.ref_allele.len() == self.alt_allele.len() }
    /// `setVariantAttribute`
    pub fn set_variant_attribute(&mut self, key: &str, value: &str) {
        self.attributes.get_or_insert_with(BTreeMap::new).insert(key.to_string(), value.to_string());
    }
}

/// `AssemblyResultSet.HAPLOTYPE_EVENT_COMPARATOR`: start, then ref allele length, then alt allele
/// (htsjdk `Allele.compareTo` between two non-reference alleles = byte-wise comparison of the bases, shorter
/// prefix first).
pub fn haplotype_event_comparator(a: &Event, b: &Event) -> Ordering {
    a.start.cmp(&b.start).then_with(|| a.ref_allele.len().cmp(&b.ref_allele.len())).then_with(|| a.alt_allele.cmp(&b.alt_allele))
}

/// GATK `EventMap` (`TreeMap<Integer, Event>` keyed by start).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct EventMap { pub map: BTreeMap<i64, Event> }

impl EventMap {
    /// `new EventMap(events)`: events are added in order; an event at an already occupied start is merged with
    /// the existing one by `make_compound_events`.
    pub fn new<I: IntoIterator<Item = Event>>(events: I) -> Self {
        let mut m = EventMap { map: BTreeMap::new() };
        for e in events { m.add_event(e); }
        m
    }

    /// `EventMap.fromHaplotype(haplotype, ref, refLoc, maxMnpDistance)`
    pub fn from_haplotype(haplotype: &Haplotype, ref_bases: &[u8], ref_loc: Loc, max_mnp_distance: i32) -> Self {
        EventMap::new(get_events(haplotype, ref_bases, ref_loc, max_mnp_distance))
    }

    /// `EventMap.fromHaplotype(haplotype, ref, maxMnpDistance)` (uses the haplotype's own location as refLoc)
    pub fn from_haplotype_own_loc(haplotype: &Haplotype, ref_bases: &[u8], max_mnp_distance: i32) -> Self {
        let loc = haplotype.genome_location.expect("haplotype has no genome location");
        EventMap::new(get_events(haplotype, ref_bases, loc, max_mnp_distance))
    }

    fn add_event(&mut self, new_event: Event) {
        match self.map.remove(&new_event.start) {
            Some(old) => { let c = make_compound_events(&old, &new_event); self.map.insert(new_event.start, c); }
            None => { self.map.insert(new_event.start, new_event); }
        }
    }

    /// `getStartPositions()` (ascending)
    pub fn get_start_positions(&self) -> impl Iterator<Item = i64> + '_ { self.map.keys().copied() }
    /// `getEvents()` (ascending start)
    pub fn get_events(&self) -> impl Iterator<Item = &Event> + '_ { self.map.values() }
    /// `getNumberOfEvents()`
    pub fn get_number_of_events(&self) -> usize { self.map.len() }

    /// `getOverlappingEvents(loc)`: events with start <= loc <= end; if one of them is a simple insertion,
    /// simple deletions that END at `loc` are excluded.
    pub fn get_overlapping_events(&self, loc: i64) -> Vec<&Event> {
        let overlapping: Vec<&Event> = self.map.range(..=loc).map(|(_, v)| v).filter(|v| v.stop >= loc).collect();
        if overlapping.iter().any(|e| e.is_simple_insertion()) {
            overlapping.into_iter().filter(|v| !(v.is_simple_deletion() && v.stop == loc)).collect()
        } else { overlapping }
    }

    /// `EventMap.buildEventMapsForHaplotypes(haplotypes, ref, refLoc, debug, maxMnpDistance)`
    pub fn build_event_maps_for_haplotypes<'a, I: IntoIterator<Item = &'a mut Haplotype>>(haplotypes: I, ref_bases: &[u8], ref_loc: Loc, max_mnp_distance: i32) {
        assert!(max_mnp_distance >= 0, "maxMnpDistance may not be negative.");
        for h in haplotypes {
            h.event_map = Some(EventMap::from_haplotype(h, ref_bases, ref_loc, max_mnp_distance));
        }
    }

    /// `EventMap.getEventStartPositions(haplotypes)`: sorted set of all event starts (event maps must be set).
    pub fn get_event_start_positions<'a, I: IntoIterator<Item = &'a Haplotype>>(haplotypes: I) -> BTreeSet<i64> {
        let mut result = BTreeSet::new();
        for h in haplotypes {
            result.extend(h.event_map.as_ref().expect("Haplotype event map has not been set").get_start_positions());
        }
        result
    }
}

/// `EventMap.getEvents(haplotype, ref, refLoc, maxMnpDistance)` (private in Java): the raw list of events implied
/// by the haplotype's cigar against `ref_bases`, in cigar order, before same-start merging.
pub fn get_events(haplotype: &Haplotype, ref_bases: &[u8], ref_loc: Loc, max_mnp_distance: i32) -> Vec<Event> {
    assert!(max_mnp_distance >= 0, "maxMnpDistance may not be negative.");
    let cigar = haplotype.cigar.as_ref().expect("haplotype has no cigar");
    let alignment = &haplotype.bases;
    if haplotype.alignment_start_hap_wrt_ref < 0 { return Vec::new(); } // Protection against SW failures
    let mut ref_pos = haplotype.alignment_start_hap_wrt_ref as usize;

    let mut proposed: Vec<Event> = Vec::new();
    let mut alignment_pos = 0usize;
    let n_elem = cigar.len();
    for (cigar_index, ce) in cigar.iter().enumerate() {
        let len = ce.len as usize;
        match ce.op {
            CigarOp::I => {
                // forbid insertions at start of contig or not resolved within the haplotype
                if ref_pos > 0 && cigar_index > 0 && cigar_index < n_elem - 1 {
                    let insertion_start = ref_loc.start + ref_pos as i64 - 1;
                    let ref_byte = ref_bases[ref_pos - 1];
                    let mut insertion_bases = Vec::with_capacity(len + 1);
                    insertion_bases.push(ref_byte); // add the padding base
                    insertion_bases.extend_from_slice(&alignment[alignment_pos..alignment_pos + len]);
                    if is_all_regular_bases(&insertion_bases) {
                        proposed.push(Event::new(ref_loc.tid, insertion_start, &[ref_byte], &insertion_bases));
                    }
                }
                alignment_pos += len;
            }
            CigarOp::S => alignment_pos += len,
            CigarOp::D => {
                if ref_pos > 0 { // forbid deletions at the beginning of a contig
                    let deletion_bases = &ref_bases[ref_pos - 1..ref_pos + len]; // add padding base
                    let deletion_start = ref_loc.start + ref_pos as i64 - 1;
                    let ref_byte = ref_bases[ref_pos - 1];
                    if is_regular_base(ref_byte) && is_all_regular_bases(deletion_bases) {
                        proposed.push(Event::new(ref_loc.tid, deletion_start, deletion_bases, &[ref_byte]));
                    }
                }
                ref_pos += len;
            }
            CigarOp::M | CigarOp::Eq | CigarOp::X => {
                // FIFO of substitutions, merged into MNPs when consecutive mismatches are <= maxMnpDistance apart
                let mut offset = 0usize;
                while offset < len {
                    let is_mismatch = |o: usize| {
                        let (r, a) = (ref_bases[ref_pos + o], alignment[alignment_pos + o]);
                        r != a && is_regular_base(r) && is_regular_base(a)
                    };
                    if !is_mismatch(offset) { offset += 1; continue; }
                    let start = offset;
                    let mut end = start;
                    let mut next = offset + 1;
                    while next < len {
                        if is_mismatch(next) {
                            if (next - end) as i64 <= max_mnp_distance as i64 { end = next; } else { break; }
                        }
                        next += 1;
                    }
                    let mut event = Event::new(ref_loc.tid, ref_loc.start + (ref_pos + start) as i64,
                        &ref_bases[ref_pos + start..=ref_pos + end], &alignment[alignment_pos + start..=alignment_pos + end]);
                    if haplotype.is_collapsed { event.set_variant_attribute(EXT_COLLAPSED_TAG, "1"); }
                    proposed.push(event);
                    offset = end + 1;
                }
                ref_pos += len;
                alignment_pos += len;
            }
            CigarOp::N | CigarOp::H | CigarOp::P => panic!("Unsupported cigar operator created during SW alignment: {}", ce.op.to_char()),
        }
    }
    proposed
}

/// `EventMap.makeCompoundEvents(e1, e2)`: merge two events with the same start (SNP+insertion, SNP+deletion or
/// insertion+deletion). Panics for other combinations, as Java.
pub fn make_compound_events(e1: &Event, e2: &Event) -> Event {
    assert!(e1.start == e2.start, "e1 and e2 must have the same start");
    if e1.is_snp() || e2.is_snp() {
        assert!(!(e1.is_snp() && e2.is_snp()), "Trying to put two overlapping SNPs in one EventMap.  This could be a CIGAR bug.");
        let (snp, indel) = if e1.is_snp() { (e1, e2) } else { (e2, e1) };
        if snp.ref_allele == indel.ref_allele {
            // SNP + insertion. Example: A -> G (e1) + A -> CT (e2) = A -> GT
            let mut alt = snp.alt_allele.clone();
            alt.extend_from_slice(&indel.alt_allele[1..]);
            Event::new(snp.tid, snp.start, &snp.ref_allele, &alt)
        } else {
            // SNP + deletion. Example:  A -> T + AC -> A = AC -> T
            Event::new(snp.tid, snp.start, &indel.ref_allele, &snp.alt_allele)
        }
    } else {
        // insertion + deletion.  Example: AC -> A + A -> AGT = AC -> AGT
        assert!((e1.is_simple_deletion() && e2.is_simple_insertion()) || (e1.is_simple_insertion() && e2.is_simple_deletion()), "Can only merge single insertion with deletion (or vice versa)");
        let (insertion, deletion) = if e1.is_simple_insertion() { (e1, e2) } else { (e2, e1) };
        Event::new(e1.tid, e1.start, &deletion.ref_allele, &insertion.alt_allele)
    }
}

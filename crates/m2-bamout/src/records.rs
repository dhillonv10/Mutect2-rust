//! Building the records of one region: the artificial haplotype reads of `HaplotypeBAMWriter.writeHaplotype`
//! and the realigned, annotated reads (`writeReadAgainstHaplotype`).
//!
//! The traversal keeps only the fields of a read the caller needs, so the attributes of the original records
//! are looked up again in the input files ([`AuxSource`]) - a side table keyed by the fields that neither
//! clipping nor realignment change.

use crate::header::{BamoutHeader, DEFAULT_HAPLOTYPE_READ_GROUP_ID};
use crate::WriterType;
use m2_active::MergedHeader;
use m2_core::haplotype::Haplotype;
use m2_core::types::{Cigar, CigarOp, Loc, Read};
use rust_htslib::bam::{self, record::Aux, Read as _};
use std::collections::HashMap;

/// An attribute value as htsjdk holds it (`SAMRecord.getAttribute`).
#[derive(Clone, Debug, PartialEq)]
pub enum AuxValue {
    Char(u8),
    /// every BAM integer type (`c C s S i I`); written with the smallest type that fits (`BinaryTagCodec.getIntegerType`)
    Int(i64),
    Float(f32),
    Double(f64),
    Str(String),
    /// a `H` attribute (htsjdk decodes it to `byte[]` and writes `B:c`)
    Hex(String),
    ArrayI8(Vec<i8>),
    ArrayU8(Vec<u8>),
    ArrayI16(Vec<i16>),
    ArrayU16(Vec<u16>),
    ArrayI32(Vec<i32>),
    ArrayU32(Vec<u32>),
    ArrayF32(Vec<f32>),
}

impl AuxValue {
    fn from_aux(a: Aux<'_>) -> AuxValue {
        match a {
            Aux::Char(c) => AuxValue::Char(c),
            Aux::I8(v) => AuxValue::Int(v as i64),
            Aux::U8(v) => AuxValue::Int(v as i64),
            Aux::I16(v) => AuxValue::Int(v as i64),
            Aux::U16(v) => AuxValue::Int(v as i64),
            Aux::I32(v) => AuxValue::Int(v as i64),
            Aux::U32(v) => AuxValue::Int(v as i64),
            Aux::Float(v) => AuxValue::Float(v),
            Aux::Double(v) => AuxValue::Double(v),
            Aux::String(s) => AuxValue::Str(s.to_string()),
            Aux::HexByteArray(s) => AuxValue::Hex(s.to_string()),
            Aux::ArrayI8(a) => AuxValue::ArrayI8(a.iter().collect()),
            Aux::ArrayU8(a) => AuxValue::ArrayU8(a.iter().collect()),
            Aux::ArrayI16(a) => AuxValue::ArrayI16(a.iter().collect()),
            Aux::ArrayU16(a) => AuxValue::ArrayU16(a.iter().collect()),
            Aux::ArrayI32(a) => AuxValue::ArrayI32(a.iter().collect()),
            Aux::ArrayU32(a) => AuxValue::ArrayU32(a.iter().collect()),
            Aux::ArrayFloat(a) => AuxValue::ArrayF32(a.iter().collect()),
        }
    }
}

/// One output record. Attributes are kept sorted the way htsjdk keeps them (`SAMBinaryTagAndValue.insert`:
/// ascending by the tag as a little-endian short, i.e. by second character, then first).
#[derive(Clone, Debug)]
pub struct OutRecord {
    pub name: String,
    pub flags: u16,
    pub tid: i32,
    /// 1-based alignment start
    pub start: i64,
    pub mapq: u8,
    pub cigar: Cigar,
    pub bases: Vec<u8>,
    /// phred values (not ASCII)
    pub quals: Vec<u8>,
    pub mate_tid: i32,
    pub mate_start: i64,
    pub tlen: i32,
    pub aux: Vec<([u8; 2], AuxValue)>,
    /// for an artificial haplotype: its index in the iteration (`haplotype_count`); the name is assigned by the
    /// writer from its global counter
    pub haplotype_index: Option<usize>,
}

fn tag_key(tag: [u8; 2]) -> i16 { (tag[0] as u16 | (tag[1] as u16) << 8) as i16 }

impl OutRecord {
    /// `SAMRecord.setAttribute(tag, value)`
    pub fn set_attribute(&mut self, tag: [u8; 2], value: AuxValue) {
        let key = tag_key(tag);
        match self.aux.binary_search_by_key(&key, |(t, _)| tag_key(*t)) {
            Ok(i) => self.aux[i].1 = value,
            Err(i) => self.aux.insert(i, (tag, value)),
        }
    }
    /// `SAMRecord.setAttribute(tag, null)`
    pub fn remove_attribute(&mut self, tag: [u8; 2]) {
        let key = tag_key(tag);
        if let Ok(i) = self.aux.binary_search_by_key(&key, |(t, _)| tag_key(*t)) { self.aux.remove(i); }
    }
    pub fn get_attribute(&self, tag: [u8; 2]) -> Option<&AuxValue> {
        let key = tag_key(tag);
        self.aux.binary_search_by_key(&key, |(t, _)| tag_key(*t)).ok().map(|i| &self.aux[i].1)
    }
}

/// The records of one region in the order `HaplotypeBAMWriter` adds them to its destination.
#[derive(Clone, Debug, Default)]
pub struct RegionBam {
    pub records: Vec<OutRecord>,
}

/// The iteration order of a Java `new HashSet<>(firstSet)` where `firstSet` is a default-constructed `HashSet`
/// filled in `insertion_order`; `hash(i)` is the element's `hashCode()`. This is the order in which
/// `Mutect2Engine.writeBamOutput` hands the called haplotypes to the writer.
///
/// A `HashMap` iterates its table by bucket index and each bucket in insertion order (resizing splits buckets
/// preserving the relative order). Buckets that Java would convert to trees (8+ colliding entries in a table of
/// 64+) keep insertion order here; with `Arrays.hashCode` of distinct base strings that essentially never happens.
///
/// The capacity of the copy depends on the Java runtime: up to JDK 18 `HashSet(Collection c)` allocates
/// `new HashMap<>(Math.max((int) (c.size() / .75f) + 1, 16))`, from JDK 19 on `HashMap.newHashMap(Math.max(c.size(), 12))`
/// (capacity for `ceil(n / 0.75)`). The two differ exactly when `n / 0.75` is a power of two >= 16 (n = 12, 24,
/// 48, ...): the older runtime then uses a table twice as large. `jdk19_or_later` selects the behaviour.
pub fn java_hash_set_order(insertion_order: &[usize], hash: impl Fn(usize) -> i32, jdk19_or_later: bool) -> Vec<usize> {
    let spread = |h: i32| -> u32 { let h = h as u32; h ^ (h >> 16) };
    let n = insertion_order.len();
    // first set: new HashSet<>() (16 buckets, load factor 0.75, doubled whenever size exceeds the threshold)
    let mut cap1 = 16usize;
    while n as f64 > cap1 as f64 * 0.75 { cap1 *= 2; }
    let mut order1: Vec<usize> = insertion_order.to_vec();
    order1.sort_by_key(|&i| spread(hash(i)) as usize & (cap1 - 1)); // stable
    // second set: new HashSet<>(Collection c)
    let initial = if jdk19_or_later { ((n.max(12) as f64) / 0.75).ceil() as usize } else { (((n as f32) / 0.75f32) as usize + 1).max(16) };
    let cap2 = initial.next_power_of_two();
    let mut order2 = order1;
    order2.sort_by_key(|&i| spread(hash(i)) as usize & (cap2 - 1));
    order2
}

/// What Mutect2 knows about one read of the likelihoods when it writes the bamout.
#[derive(Clone, Debug)]
pub struct ReadAnnotation {
    /// `Haplotype.hashCode()` of the read's best haplotype if the read is informative (the `HC` tag set by
    /// `AlignmentUtils.createReadAlignedToRef`)
    pub haplotype_hash: Option<i32>,
    /// genome location of the read's best haplotype (`AR`)
    pub alignment_region: Loc,
    /// the entries `annotateReadLikelihoodsWithSupportedAlleles` appends to `XA`: (call start, allele index)
    pub supported_alleles: Vec<(i64, usize)>,
}

fn loc_string(contig: &str, loc: Loc) -> String { format!("{}:{}-{}", contig, loc.start, loc.end) }

/// `HaplotypeBAMWriter.writeHaplotype`
pub fn haplotype_record(haplotype: &Haplotype, padded_ref_loc: Loc, is_among_best: bool, callable_region: Loc, contig: &str, haplotype_count: usize) -> OutRecord {
    let mut rec = OutRecord {
        name: String::new(),
        flags: 16, // setFlags(SAMFlag.READ_REVERSE_STRAND.intValue())
        tid: padded_ref_loc.tid,
        start: padded_ref_loc.start + haplotype.alignment_start_hap_wrt_ref as i64,
        mapq: if is_among_best { 60 } else { 0 },
        cigar: haplotype.cigar.clone().unwrap_or_default(),
        bases: haplotype.bases.clone(),
        quals: vec![b'!'; haplotype.bases.len()], // Utils.dupBytes((byte) '!', length): the phred VALUE 33
        mate_tid: -1,
        mate_start: 0,
        tlen: 0,
        aux: Vec::new(),
        haplotype_index: Some(haplotype_count),
    };
    rec.set_attribute(*b"HC", AuxValue::Int(haplotype.java_hash_code() as i64));
    rec.set_attribute(*b"RG", AuxValue::Str(DEFAULT_HAPLOTYPE_READ_GROUP_ID.to_string()));
    rec.set_attribute(*b"CR", AuxValue::Str(loc_string(contig, callable_region)));
    // [engine-b] AssemblyBasedCallerUtils.EXT_COLLAPSED_TAG: a haplotype changed by the flow uncollapsing step
    if haplotype.is_collapsed { rec.set_attribute(*b"XC", AuxValue::Str("1".to_string())); }
    rec
}

/// Key of a read that survives clipping and realignment: name, flags, mapping quality, mate position and
/// template length.
type ReadKey = (Vec<u8>, u16, u8, i32, i64, i32);

struct Original {
    file: usize,
    start: i64,
    /// read-group id as written in the file
    rg: Option<String>,
    aux: Vec<([u8; 2], AuxValue)>,
}

/// Per-thread access to the attributes of the original records (one indexed reader per input file).
pub struct AuxSource {
    readers: Vec<bam::IndexedReader>,
    /// per file: merged tid -> tid in that file
    tids: Vec<Vec<Option<u32>>>,
    /// per file: contig index translation into the merged dictionary (`None`: same dictionary)
    tid_maps: Vec<Option<m2_active::TidMap>>,
    record: bam::Record,
    /// `--pileup-detection`: add the `MZ` tag `PileupBasedAlleles.addMismatchPercentageToRead` leaves on the reads
    pub mismatch_tag: Option<MismatchTag>,
    /// the bases of the contig of the next [`region_records`] call (upper case); only read for `MZ` of records
    /// without an `NM` tag
    pub contig_reference: Option<std::sync::Arc<Vec<u8>>>,
}

/// With `--pileup-detection`, `Mutect2Engine.isActive` calls `PileupBasedAlleles.addMismatchPercentageToRead` for
/// every read of every pileup, so each read that covers a locus of the traversal intervals carries
/// `MZ = (int) (1000.0 * (NM - indel bases) / aligned bases)` into the bamout.
#[derive(Clone, Debug)]
pub struct MismatchTag {
    /// the traversal intervals, sorted; empty = everything
    pub intervals: std::sync::Arc<Vec<Loc>>,
}

/// htsjdk `SequenceUtil.basesEqual`: equality of the IUPAC code sets (anything else is unequal)
fn sam_bases_equal(a: u8, b: u8) -> bool {
    fn mask(b: u8) -> u8 {
        match b.to_ascii_uppercase() {
            b'A' => 1, b'C' => 2, b'G' => 4, b'T' | b'U' => 8, b'M' => 3, b'R' => 5, b'W' => 9, b'S' => 6, b'Y' => 10, b'K' => 12,
            b'V' => 7, b'H' => 11, b'D' => 13, b'B' => 14, b'N' | b'.' => 15, _ => 0,
        }
    }
    mask(a) != 0 && mask(a) == mask(b)
}

impl MismatchTag {
    /// The `MZ` value of a record, `None` if the read is in no pileup of the traversal.
    fn value(&self, rec: &bam::Record, tid: i32, nm: Option<i64>, reference: Option<&[u8]>) -> Result<Option<i64>, String> {
        use rust_htslib::bam::record::Cigar as C;
        let mut pos = rec.pos() + 1;
        let mut read_pos = 0usize;
        let (mut in_pileup, mut indel, mut aligned, mut mismatches) = (false, 0i64, 0i64, 0i64);
        let seq = rec.seq();
        for c in rec.cigar().iter() {
            let len = c.len() as i64;
            match c {
                C::Match(_) | C::Equal(_) | C::Diff(_) | C::Del(_) => {
                    // LocusIteratorByState: one pileup element per reference position of M, =, X and D
                    if !in_pileup {
                        in_pileup = self.intervals.is_empty() || self.intervals.iter().any(|l| l.tid == tid && l.start <= pos + len - 1 && pos <= l.end);
                    }
                    if matches!(c, C::Del(_)) { indel += len; } else {
                        aligned += len;
                        if nm.is_none() {
                            let reference = reference.ok_or("bamout: the reference is needed for the MZ tag of a read without NM")?;
                            for i in 0..len as usize {
                                let r = reference.get((pos - 1) as usize + i).copied().unwrap_or(0);
                                if !sam_bases_equal(seq.encoded_base(read_pos + i).pipe_decode(), r) { mismatches += 1; }
                            }
                        }
                        read_pos += len as usize;
                    }
                    pos += len;
                }
                C::Ins(_) => { indel += len; read_pos += len as usize; }
                C::SoftClip(_) => read_pos += len as usize,
                C::RefSkip(_) => pos += len,
                C::HardClip(_) | C::Pad(_) => {}
            }
        }
        if !in_pileup || aligned == 0 { return Ok(None); }
        // SequenceUtil.calculateSamNmTag = mismatches + inserted and deleted bases
        let nm = nm.unwrap_or(mismatches + indel);
        Ok(Some((1000.0 * (nm - indel) as f64 / aligned as f64) as i32 as i64))
    }
}
trait PipeDecode { fn pipe_decode(self) -> u8; }
impl PipeDecode for u8 { fn pipe_decode(self) -> u8 { b"=ACMGRSVTWYHKDBN"[(self & 15) as usize] } }

impl AuxSource {
    pub fn open(bam_paths: &[String], header: &MergedHeader) -> Result<Self, String> { Self::open_with_reference(bam_paths, header, None) }

    /// `reference`: the FASTA, needed to decode CRAM inputs. MD/NM tags that samtools dropped when it wrote the
    /// CRAM are not regenerated (`CRAM_OPT_DECODE_MD` off): htsjdk does not regenerate them either, so GATK's
    /// bamout of a CRAM input carries only the tags stored in the file.
    pub fn open_with_reference(bam_paths: &[String], header: &MergedHeader, reference: Option<&str>) -> Result<Self, String> {
        let mut readers = Vec::new();
        let mut tids = Vec::new();
        for p in bam_paths {
            let r = m2_active::bam_input::open_indexed(std::path::Path::new(p), reference.map(std::path::Path::new)).map_err(|e| e.to_string())?;
            // SAFETY: the htsFile is owned by `r` and alive; the option takes one int argument.
            unsafe { rust_htslib::htslib::hts_set_opt(r.htsfile(), rust_htslib::htslib::hts_fmt_option_CRAM_OPT_DECODE_MD, 0 as std::os::raw::c_int); }
            tids.push(header.seq_dict.names.iter().map(|n| r.header().tid(n.as_bytes())).collect());
            readers.push(r);
        }
        let tid_maps = (0..bam_paths.len()).map(|i| header.tid_map(i).cloned()).collect();
        Ok(AuxSource { readers, tids, tid_maps, record: bam::Record::new(), mismatch_tag: None, contig_reference: None })
    }

    /// All records overlapping `loc`, by key.
    fn fetch(&mut self, loc: Loc) -> Result<HashMap<ReadKey, Vec<Original>>, String> {
        let mut out: HashMap<ReadKey, Vec<Original>> = HashMap::new();
        for (file, reader) in self.readers.iter_mut().enumerate() {
            let Some(tid) = self.tids[file][loc.tid as usize] else { continue };
            reader.fetch((tid, (loc.start - 1).max(0), loc.end)).map_err(|e| e.to_string())?;
            while let Some(r) = reader.read(&mut self.record) {
                r.map_err(|e| e.to_string())?;
                m2_active::bam_input::remap_record(&mut self.record, self.tid_maps[file].as_ref());
                let rec = &self.record;
                let mut aux = Vec::new();
                let mut rg = None;
                for item in rec.aux_iter() {
                    let Ok((tag, value)) = item else { break };
                    if tag.len() != 2 { continue; }
                    let v = AuxValue::from_aux(value);
                    if tag == b"RG" { if let AuxValue::Str(s) = &v { rg = Some(s.clone()); } }
                    aux.push(([tag[0], tag[1]], v));
                }
                if let Some(mz) = &self.mismatch_tag {
                    if !rec.is_unmapped() && !aux.iter().any(|(t, _)| t == b"MZ") {
                        let nm = aux.iter().find(|(t, _)| t == b"NM").and_then(|(_, v)| if let AuxValue::Int(i) = v { Some(*i) } else { None });
                        if let Some(v) = mz.value(rec, loc.tid, nm, self.contig_reference.as_ref().map(|r| r.as_slice()))? { aux.push((*b"MZ", AuxValue::Int(v))); }
                    }
                }
                // readTags keeps the attributes sorted; a repeated tag keeps its last value
                aux.sort_by_key(|(t, _)| tag_key(*t));
                aux.reverse();
                aux.dedup_by_key(|(t, _)| *t);
                aux.reverse();
                let key: ReadKey = (rec.qname().to_vec(), rec.flags(), rec.mapq(), rec.mtid(), rec.mpos() + 1, rec.insert_size() as i32);
                out.entry(key).or_default().push(Original { file, start: rec.pos() + 1, rg, aux });
            }
        }
        Ok(out)
    }
}

/// The records `HaplotypeBAMWriter.writeReadsAlignedToHaplotypes` adds for one region.
///
/// * `haplotypes`: the haplotypes of the likelihoods (`readLikelihoods.alleles()`), `called_in_insertion_order`:
///   indices of the called haplotypes in the order of their insertion into `CalledHaplotypes`;
/// * `reads_by_sample` / `annotations`: `readLikelihoods.sampleEvidence(s)` and what is known about each read;
/// * `jdk19_or_later`: see [`java_hash_set_order`];
/// * `fetch_loc`: the padded span of the original assembly region (every read of the region overlaps it in the
///   input files).
#[allow(clippy::too_many_arguments)]
pub fn region_records(writer_type: WriterType, jdk19_or_later: bool, haplotypes: &[Haplotype], called_in_insertion_order: &[usize], padded_reference_loc: Loc, callable_region: Loc,
                      reads_by_sample: &[Vec<Read>], annotations: &[Vec<ReadAnnotation>], fetch_loc: Loc, header: &MergedHeader, bam_header: &BamoutHeader,
                      source: &mut AuxSource) -> Result<RegionBam, String> {
    region_records_with(writer_type, jdk19_or_later, haplotypes, called_in_insertion_order, padded_reference_loc, callable_region, reads_by_sample, annotations, fetch_loc, header, bam_header, source, true)
}

/// [`region_records`]; `annotate_regions`: false for a caller that does not run
/// `AssemblyBasedCallerUtils.annotateReadLikelihoodsWithRegions` (FilterAlignmentArtifacts): the reads then get no
/// `AR` / `CR` tags.
#[allow(clippy::too_many_arguments)]
pub fn region_records_with(writer_type: WriterType, jdk19_or_later: bool, haplotypes: &[Haplotype], called_in_insertion_order: &[usize], padded_reference_loc: Loc, callable_region: Loc,
                      reads_by_sample: &[Vec<Read>], annotations: &[Vec<ReadAnnotation>], fetch_loc: Loc, header: &MergedHeader, bam_header: &BamoutHeader,
                      source: &mut AuxSource, annotate_regions: bool) -> Result<RegionBam, String> {
    let contig = header.seq_dict.name(padded_reference_loc.tid).to_string();
    let mut out = RegionBam::default();
    match writer_type {
        WriterType::CalledHaplotypes | WriterType::CalledHaplotypesNoReads => {
            if called_in_insertion_order.is_empty() { return Ok(out); }
            // writeHaplotypesAsReads(calledHaplotypes, calledHaplotypes, ...): iteration order of the HashSet copy
            let order = java_hash_set_order(called_in_insertion_order, |i| haplotypes[i].java_hash_code(), jdk19_or_later);
            for (index, &h) in order.iter().enumerate() {
                out.records.push(haplotype_record(&haplotypes[h], padded_reference_loc, true, callable_region, &contig, index));
            }
        }
        WriterType::AllPossibleHaplotypes => {
            // writeHaplotypesAsReads(haplotypes, new LinkedHashSet<>(haplotypes), ...)
            for (index, h) in haplotypes.iter().enumerate() {
                out.records.push(haplotype_record(h, padded_reference_loc, true, callable_region, &contig, index));
            }
        }
        WriterType::NoHaplotypes => {}
    }
    if !writer_type.writes_reads() || reads_by_sample.iter().all(|r| r.is_empty()) { return Ok(out); }

    let mut originals = source.fetch(fetch_loc)?;
    let callable = loc_string(&contig, callable_region);
    for (reads, annos) in reads_by_sample.iter().zip(annotations) {
        for (read, anno) in reads.iter().zip(annos) {
            let key: ReadKey = (read.name.as_bytes().to_vec(), read.flags, read.mapq, read.mate_tid, read.mate_start, read.tlen);
            let merged_rg = header.read_groups.get(read.read_group as usize).map(|g| g.id.as_str());
            let candidates = originals.get_mut(&key).ok_or_else(|| format!("bamout: original record of read {} not found in {}", read.name, loc_string(&contig, fetch_loc)))?;
            // several records with the same key: same read group first, then the closest original start
            let rg_matches = |o: &Original| match (&o.rg, merged_rg) {
                (Some(rg), Some(m)) => bam_header.rg_translation[o.file].get(rg).map(|s| s.as_str()) == Some(m),
                (None, None) => true,
                _ => false,
            };
            let best = (0..candidates.len()).min_by_key(|&i| (!rg_matches(&candidates[i]), (candidates[i].start - read.start).abs())).expect("candidate");
            let original = &candidates[best];
            let mut rec = OutRecord {
                name: read.name.clone(),
                flags: read.flags,
                tid: read.tid,
                start: read.start,
                mapq: read.mapq,
                cigar: read.cigar.clone(),
                bases: read.bases.clone(),
                quals: read.quals.clone(),
                mate_tid: read.mate_tid,
                mate_start: read.mate_start,
                tlen: read.tlen,
                aux: original.aux.clone(),
                haplotype_index: None,
            };
            // MergingSamRecordIterator: read-group and program-group ids are translated when ids collided
            if bam_header.has_read_group_collisions {
                if let Some(AuxValue::Str(old)) = rec.get_attribute(*b"RG").cloned() {
                    match bam_header.rg_translation[original.file].get(&old) {
                        Some(new) => rec.set_attribute(*b"RG", AuxValue::Str(new.clone())),
                        None => rec.remove_attribute(*b"RG"),
                    }
                }
            }
            if bam_header.has_program_group_collisions {
                if let Some(AuxValue::Str(old)) = rec.get_attribute(*b"PG").cloned() {
                    match bam_header.pg_translation[original.file].get(&old) {
                        Some(new) => rec.set_attribute(*b"PG", AuxValue::Str(new.clone())),
                        None => rec.remove_attribute(*b"PG"),
                    }
                }
            }
            if m2_active::bam_input::flow_tags::enabled() {
                // [engine-b] flow engines: the indel quality slots carry the tp / t0 tags, hard-clipped with the bases
                // (SAMRecordToGATKReadAdapter.hardClipAttributes); the BI / BD attributes stay those of the input
                // a read of the vestigial `ti` format carries that tag in the `tp` slot
                let ti_format = read.base_del_quals.as_ref().and_then(|q| q.first()) == Some(&m2_active::bam_input::flow_tags::TI_FORMAT);
                if let Some(tp) = &read.base_ins_quals { rec.set_attribute(if ti_format { *b"ti" } else { *b"tp" }, AuxValue::ArrayI8(tp.iter().map(|&v| v as i8).collect())); }
                if let Some(t0) = read.base_del_quals.as_ref().filter(|q| !ti_format && q.first() != Some(&m2_active::bam_input::flow_tags::NO_T0)) {
                    rec.set_attribute(*b"t0", AuxValue::Str(t0.iter().map(|&v| v.wrapping_add(33) as char).collect()));
                }
            } else {
            // base insertion / deletion qualities travel with the read (clipped, capped by cleanOverlappingReadPairs)
            for (tag, quals) in [(*b"BI", &read.base_ins_quals), (*b"BD", &read.base_del_quals)] {
                match quals {
                    Some(q) => rec.set_attribute(tag, AuxValue::Str(q.iter().map(|&v| (v.min(93) + 33) as char).collect())),
                    None => rec.remove_attribute(tag),
                }
            }
            }
            if let Some(h) = anno.haplotype_hash { rec.set_attribute(*b"HC", AuxValue::Int(h as i64)); }
            if annotate_regions {
                rec.set_attribute(*b"AR", AuxValue::Str(loc_string(&contig, anno.alignment_region)));
                rec.set_attribute(*b"CR", AuxValue::Str(callable.clone()));
            }
            if !anno.supported_alleles.is_empty() {
                let mut xa = match rec.get_attribute(*b"XA") {
                    Some(AuxValue::Str(prev)) => format!("{prev}, "),
                    _ => String::new(),
                };
                for (i, (start, allele)) in anno.supported_alleles.iter().enumerate() {
                    if i > 0 { xa.push_str(", "); }
                    xa.push_str(&format!("{contig}:{start}={allele}"));
                }
                rec.set_attribute(*b"XA", AuxValue::Str(xa));
            }
            out.records.push(rec);
        }
    }
    Ok(out)
}

/// BAM cigar operator code
pub(crate) fn cigar_op_code(op: CigarOp) -> u32 {
    match op { CigarOp::M => 0, CigarOp::I => 1, CigarOp::D => 2, CigarOp::N => 3, CigarOp::S => 4, CigarOp::H => 5, CigarOp::P => 6, CigarOp::Eq => 7, CigarOp::X => 8 }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hash_set_order() {
        // ground truth from OpenJDK 21: `new HashSet<>(first)` where `first` is a default HashSet of objects with the
        // given hashCode() inserted in the given order (tests/data/java_hashset_order.txt: "inserted -> iterated")
        let text = include_str!("../tests/data/java_hashset_order.txt");
        let mut cases = 0;
        for line in text.lines() {
            let (input, expected) = line.split_once(" -> ").unwrap();
            let hashes: Vec<i32> = input.split(',').map(|x| x.parse().unwrap()).collect();
            let expected: Vec<i32> = expected.split(',').filter(|x| !x.is_empty()).map(|x| x.parse().unwrap()).collect();
            let order = java_hash_set_order(&(0..hashes.len()).collect::<Vec<_>>(), |i| hashes[i], true);
            assert_eq!(order.iter().map(|&i| hashes[i]).collect::<Vec<_>>(), expected);
            cases += 1;
        }
        assert_eq!(cases, 8);
    }

    #[test]
    fn attribute_order() {
        let mut r = OutRecord { name: String::new(), flags: 0, tid: 0, start: 1, mapq: 0, cigar: Vec::new(), bases: vec![], quals: vec![], mate_tid: -1, mate_start: 0, tlen: 0, aux: vec![], haplotype_index: None };
        for t in [b"RG", b"MD", b"NM", b"AS", b"XA", b"OQ", b"UQ", b"MQ", b"PG", b"CR", b"AR", b"HC"] { r.set_attribute(*t, AuxValue::Int(0)); }
        let tags: Vec<String> = r.aux.iter().map(|(t, _)| String::from_utf8_lossy(t).to_string()).collect();
        assert_eq!(tags.join(" "), "XA HC MD PG RG NM MQ OQ UQ AR CR AS");
    }
}

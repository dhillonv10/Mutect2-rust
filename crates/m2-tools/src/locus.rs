//! A `LocusWalker` traversal: ports of GATK `LocusIteratorByState`, `AlignmentStateMachine`, `ReadStateManager`,
//! `PerSampleReadStateManager`, `SamplePartitioner` and the two downsamplers behind `--max-depth-per-sample`
//! (`ReservoirDownsampler` per alignment start, `LevelingDownsampler` across alignment starts), restricted to the
//! traversal intervals as `IntervalOverlappingIterator` does.

use crate::commons::Well19937c;
use crate::Res;
use m2_active::bam_input::{MergedBamReader, RecordExtra};
use m2_active::local_util::{get_adaptor_boundary, is_base_inside_adaptor};
use m2_active::MergedHeader;
use m2_core::types::*;
use m2_likelihood::java_hash::java_grouping_by_order;
use m2_math::random::JavaRandom;

/// `AlignmentStateMachine`
pub struct State {
    pub read: Read,
    adaptor_boundary: i64,
    /// currentCigarElementOffset
    pub elem: isize,
    /// the current element is non-null
    has_elem: bool,
    /// offsetIntoCurrentCigarElement
    pub off: i64,
    pub read_offset: i64,
    pub genome_offset: i64,
}

impl State {
    fn new(read: Read) -> State {
        let adaptor_boundary = get_adaptor_boundary(&read);
        State { read, adaptor_boundary, elem: -1, has_elem: false, off: -1, read_offset: -1, genome_offset: -1 }
    }

    /// `stepForwardOnGenome()`: the operator of the new position, `None` past the end of the read.
    fn step_forward_on_genome(&mut self) -> Res<Option<CigarOp>> {
        loop {
            if !self.has_elem || (self.off + 1) >= self.read.cigar[self.elem as usize].len as i64 {
                self.elem += 1;
                if (self.elem as usize) < self.read.cigar.len() {
                    self.has_elem = true;
                    self.off = -1;
                    continue;
                } else {
                    if self.has_elem && self.elem >= 1 && self.read.cigar[self.elem as usize - 1].op == CigarOp::D {
                        return Err(format!("read {} ends with deletion. Cigar: {}. Although the SAM spec technically permits such reads, this is often indicative of malformed files.", self.read.name, cigar_to_string(&self.read.cigar)).into());
                    }
                    self.off = 0;
                    self.read_offset = self.read.bases.len() as i64;
                    self.has_elem = false;
                    self.genome_offset += 1;
                    return Ok(None);
                }
            }
            self.off += 1;
            let e = self.read.cigar[self.elem as usize];
            let mut done = false;
            match e.op {
                CigarOp::H | CigarOp::P => self.off = e.len as i64,
                CigarOp::I | CigarOp::S => {
                    self.off = e.len as i64;
                    self.read_offset += e.len as i64;
                }
                CigarOp::D => {
                    if self.read_offset < 0 {
                        return Err(format!("read {} starts with deletion. Cigar: {}. Although the SAM spec technically permits such reads, this is often indicative of malformed files.", self.read.name, cigar_to_string(&self.read.cigar)).into());
                    }
                    self.genome_offset += 1;
                    done = true;
                }
                CigarOp::N => {
                    self.genome_offset += 1;
                    done = true;
                }
                CigarOp::M | CigarOp::Eq | CigarOp::X => {
                    self.read_offset += 1;
                    self.genome_offset += 1;
                    done = true;
                }
            }
            if done {
                return Ok(Some(e.op));
            }
        }
    }

    #[inline]
    pub fn op(&self) -> CigarOp {
        self.read.cigar[self.elem as usize].op
    }
    #[inline]
    pub fn genome_position(&self) -> i64 {
        self.read.start + self.genome_offset
    }
}

/// `LevelingDownsampler.levelGroups` on the states of one sample (grouped by alignment start = genome offset).
fn level(states: &mut Vec<State>, target: usize, well: &mut Well19937c) {
    // groupByAlignmentStart
    let mut group_sizes: Vec<usize> = Vec::new();
    let mut last: Option<i64> = None;
    for s in states.iter() {
        if last != Some(s.genome_offset) {
            group_sizes.push(0);
            last = Some(s.genome_offset);
        }
        *group_sizes.last_mut().unwrap() += 1;
    }
    let original = group_sizes.clone();
    let total: usize = group_sizes.iter().sum();
    if total <= target {
        return;
    }
    let mut to_remove = total - target;
    let mut g = 0;
    let mut unmodifiable = 0;
    while to_remove > 0 && unmodifiable < group_sizes.len() {
        if group_sizes[g] > 1 {
            group_sizes[g] -= 1;
            to_remove -= 1;
            unmodifiable = 0;
        } else {
            unmodifiable += 1;
        }
        g = (g + 1) % group_sizes.len();
    }
    let mut keep = vec![true; total];
    let mut base = 0;
    for (gi, &size) in original.iter().enumerate() {
        let k = group_sizes[gi];
        if k < size {
            for flag in keep.iter_mut().skip(base).take(size) {
                *flag = false;
            }
            for idx in well.next_permutation(size, k) {
                keep[base + idx] = true;
            }
        }
        base += size;
    }
    let mut i = 0;
    states.retain(|_| {
        i += 1;
        keep[i - 1]
    });
}


/// The read states at one locus.
pub struct Pileup<'a> {
    states: &'a [Vec<State>],
    sample_order: &'a [usize],
    pos: i64,
}

impl<'a> Pileup<'a> {
    /// The states that contribute a pileup element at this locus (`includeReadsWithDeletionAtLoci`, no `N`, not
    /// inside the adaptor), sample by sample in the order of GATK's sample map.
    pub fn for_each(&self, mut f: impl FnMut(&'a State)) {
        let states: &'a [Vec<State>] = self.states;
        for &si in self.sample_order {
            for st in &states[si] {
                if st.op() == CigarOp::N || is_base_inside_adaptor(&st.read, st.adaptor_boundary, self.pos) {
                    continue;
                }
                f(st);
            }
        }
    }
    pub fn is_empty(&self) -> bool {
        let mut any = false;
        self.for_each(|_| any = true);
        !any
    }
}

/// Read filter of a walker: true = keep.
pub type ReadFilter<'a> = Box<dyn FnMut(&Read, &RecordExtra, &MergedHeader) -> bool + 'a>;

pub struct LocusWalker<'a> {
    reader: MergedBamReader,
    pub header: MergedHeader,
    locs: Vec<Loc>,
    target: usize,
    filter: ReadFilter<'a>,
}

impl<'a> LocusWalker<'a> {
    /// `locs`: sorted, merged traversal intervals. `max_depth_per_sample`: 0 = no downsampling.
    pub fn new(mut reader: MergedBamReader, header: MergedHeader, locs: Vec<Loc>, max_depth_per_sample: usize, filter: ReadFilter<'a>) -> Res<LocusWalker<'a>> {
        // read queries: nearby intervals are fetched together, the reads are then tested against the real intervals
        const COALESCE_GAP: i64 = 20_000;
        let mut spans: Vec<Loc> = Vec::new();
        for l in &locs {
            match spans.last_mut() {
                Some(p) if p.tid == l.tid && l.start - p.end <= COALESCE_GAP => p.end = l.end,
                _ => spans.push(*l),
            }
        }
        reader.set_traversal_bounds(&spans, &header).map_err(|e| e.to_string())?;
        Ok(LocusWalker { reader, header, locs, target: max_depth_per_sample, filter })
    }

    fn next_read(&mut self) -> Res<Option<Read>> {
        loop {
            let Some((read, extra)) = self.reader.next_read(&self.header).map_err(|e| e.to_string())? else { return Ok(None) };
            // reads overlapping the traversal intervals only (an unmapped read occupies one base)
            let end = if read.is_unmapped() { read.start } else { read.start + cigar_ref_len(&read.cigar).max(1) - 1 };
            let i = self.locs.partition_point(|l| (l.tid, l.end) < (read.tid, read.start));
            if !(i < self.locs.len() && self.locs[i].tid == read.tid && self.locs[i].start <= end) {
                continue;
            }
            if (self.filter)(&read, &extra, &self.header) {
                return Ok(Some(read));
            }
        }
    }

    /// Calls `on_locus(tid, pos, pileup)` for every locus inside the intervals that has a non-empty pileup, in
    /// traversal order.
    pub fn walk(&mut self, on_locus: &mut dyn FnMut(i32, i64, &Pileup) -> Res<()>) -> Res<()> {
        self.walk_with_apply(false, on_locus, &mut |_| Ok(()))
    }

    /// [`LocusWalker::walk`] for a tool whose `apply` draws from GATK's global random generator
    /// (`Utils.getRandomGenerator()`), which the `ReservoirDownsampler`s of `--max-depth-per-sample` share:
    /// `on_locus` sees the pileup, and `on_apply` is called with the generator at the moment GATK calls `apply` for
    /// that locus. Without user intervals (`lookahead` false) the `LocusIteratorByState` is consumed directly, so
    /// `apply` follows the collection of the reads of its own locus. With intervals GATK wraps it in an
    /// `IntervalOverlappingIterator`, which loads the next overlapping locus before it hands out the current
    /// one, so the draws of that collection come first.
    pub fn walk_with_apply(&mut self, lookahead: bool, on_locus: &mut dyn FnMut(i32, i64, &Pileup) -> Res<()>, on_apply: &mut dyn FnMut(&mut JavaRandom) -> Res<()>) -> Res<()> {
        let mut held = false;
        // LinkedHashMap over the HashSet of sample names: iteration order of the hash set
        let sample_order: Vec<usize> = java_grouping_by_order(&self.header.samples);
        let n_samples = self.header.samples.len();
        let target = self.target;
        let downsampling = target > 0;
        let mut states: Vec<Vec<State>> = (0..n_samples).map(|_| Vec::new()).collect();
        let mut total_states = 0usize;
        let mut rng = JavaRandom::gatk();
        let mut well = Well19937c::gatk();
        let mut peek: Option<Read> = self.next_read()?;
        let mut pending: Vec<Vec<Read>> = (0..n_samples).map(|_| Vec::new()).collect();
        let mut seen: Vec<i32> = vec![0; n_samples];
        let mut loc_cursor = 0usize;

        while total_states > 0 || peek.is_some() {
            // ReadStateManager.collectPendingReads
            if peek.is_some() {
                let (first_tid, first_start) = if total_states == 0 {
                    let p = peek.as_ref().unwrap();
                    (p.tid, p.start)
                } else {
                    let s = sample_order.iter().find_map(|&si| states[si].first()).unwrap();
                    (s.read.tid, s.genome_position())
                };
                while peek.as_ref().is_some_and(|p| p.tid == first_tid && p.start == first_start) {
                    let read = peek.take().unwrap();
                    peek = self.next_read()?;
                    let si = read.sample as usize;
                    if si >= n_samples {
                        return Err(format!("read {} has no sample", read.name).into());
                    }
                    if !downsampling {
                        pending[si].push(read);
                    } else {
                        // ReservoirDownsampler.submit
                        seen[si] += 1;
                        if seen[si] as usize <= target {
                            pending[si].push(read);
                        } else {
                            let slot = rng.next_int_bound(seen[si]) as usize;
                            if slot < target {
                                pending[si][slot] = read;
                            }
                        }
                    }
                }
                for &si in &sample_order {
                    seen[si] = 0;
                    if pending[si].is_empty() {
                        continue;
                    }
                    for read in pending[si].drain(..) {
                        let mut st = State::new(read);
                        if st.step_forward_on_genome()?.is_some() {
                            states[si].push(st);
                            total_states += 1;
                        }
                    }
                    if downsampling && states[si].len() > target {
                        let before = states[si].len();
                        level(&mut states[si], target, &mut well);
                        total_states -= before - states[si].len();
                    }
                }
            }
            // the pileup at the location of the first state
            if let Some(first) = sample_order.iter().find_map(|&si| states[si].first()) {
                let (tid, pos) = (first.read.tid, first.genome_position());
                while loc_cursor < self.locs.len() && (self.locs[loc_cursor].tid, self.locs[loc_cursor].end) < (tid, pos) {
                    loc_cursor += 1;
                }
                if loc_cursor < self.locs.len() && self.locs[loc_cursor].tid == tid && self.locs[loc_cursor].start <= pos {
                    let pileup = Pileup { states: &states, sample_order: &sample_order, pos };
                    if !pileup.is_empty() {
                        if held {
                            on_apply(&mut rng)?;
                        }
                        on_locus(tid, pos, &pileup)?;
                        if lookahead {
                            held = true;
                        } else {
                            on_apply(&mut rng)?;
                        }
                    }
                }
            }
            // readStates.updateReadStates()
            for per_sample in states.iter_mut() {
                let mut err = None;
                let before = per_sample.len();
                per_sample.retain_mut(|st| match st.step_forward_on_genome() {
                    Ok(op) => op.is_some(),
                    Err(e) => {
                        err = Some(e);
                        false
                    }
                });
                if let Some(e) = err {
                    return Err(e);
                }
                total_states -= before - per_sample.len();
            }
        }
        if held {
            on_apply(&mut rng)?;
        }
        Ok(())
    }
}

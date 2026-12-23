//! `utils/read/Fragment.java`

use m2_core::read_utils;
use m2_core::types::{Loc, Read};

/// Anything with a genomic interval (htsjdk `Locatable`).
pub trait Locatable {
    fn loc(&self) -> Loc;
}

impl Locatable for Read {
    /// `GATKRead` as a `Locatable`: contig = assigned contig, `getStart()`/`getEnd()` (0 for unmapped reads).
    fn loc(&self) -> Loc { Loc::new(self.tid, read_utils::get_start(self), read_utils::get_end(self)) }
}

/// `Fragment`: one read or a read pair, with the interval spanned by its reads.
#[derive(Clone, Debug)]
pub struct Fragment {
    /// one or two reads, in the order given at construction (`Fragment.getReads()`)
    pub reads: Vec<Read>,
    pub interval: Loc,
}

impl Fragment {
    /// `new Fragment(GATKRead)`
    pub fn from_read(read: &Read) -> Self {
        let (s, e) = (read_utils::get_start(read), read_utils::get_end(read));
        Fragment { reads: vec![read.clone()], interval: Loc::new(read.tid, s.min(e), s.max(e)) }
    }

    /// `new Fragment(Pair<GATKRead, GATKRead>)`
    pub fn from_pair(left: &Read, right: &Read) -> Self {
        let start = read_utils::get_start(left).min(read_utils::get_start(right));
        let end = read_utils::get_end(left).max(read_utils::get_end(right));
        Fragment { reads: vec![left.clone(), right.clone()], interval: Loc::new(left.tid, start.min(end), start.max(end)) }
    }

    /// `Fragment.create(List<GATKRead>)`; panics unless there are one or two reads (Java throws).
    pub fn create(reads: &[&Read]) -> Self {
        assert!(reads.len() <= 2, "Cannot construct fragment from more than two reads");
        assert!(!reads.is_empty(), "Need one or two reads to construct a fragment");
        if reads.len() == 1 { Self::from_read(reads[0]) } else { Self::from_pair(reads[0], reads[1]) }
    }

    /// `Fragment.createAndAvoidFailure(List<GATKRead>)`
    pub fn create_and_avoid_failure(reads: &[&Read]) -> Self {
        if reads.len() <= 2 {
            return Self::create(reads);
        }
        let non_supplementary: Vec<&Read> =
            reads.iter().copied().filter(|r| !(r.is_duplicate() || r.is_secondary() || r.is_supplementary())).collect();
        if non_supplementary.len() > 2 {
            Self::create(&non_supplementary[..2])
        } else if non_supplementary.is_empty() {
            Self::create(&reads[..1])
        } else {
            Self::create(&non_supplementary)
        }
    }

    pub fn get_reads(&self) -> &[Read] { &self.reads }
    pub fn get_start(&self) -> i64 { self.interval.start }
    pub fn get_end(&self) -> i64 { self.interval.end }
}

impl Locatable for Fragment {
    fn loc(&self) -> Loc { self.interval }
}

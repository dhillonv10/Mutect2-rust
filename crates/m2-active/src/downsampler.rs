//! Downsampling exactly as Mutect2 configures it: `Mutect2.createDownsampler()` overrides the
//! AssemblyRegionWalker default (PositionalDownsampler) with
//! `new MutectDownsampler(maxReadsPerAlignmentStart = 50, maxSuspiciousReadsPerAlignmentStart = 0, stride = 1)`.
//! When a stride holds more than `maxReadsPerAlignmentStart * stride` reads, only reads with MAPQ > 50 are
//! offered to a `ReservoirDownsampler`, which draws from GATK's global `java.util.Random`
//! (seed 47382911) - one `nextInt(totalReadsSeen)` per read beyond the reservoir size, in stream order.

use crate::local_util::JavaRandom;
use m2_core::types::Read;

/// `MutectDownsampler.SUSPICIOUS_MAPPING_QUALITY`
const SUSPICIOUS_MAPPING_QUALITY: u8 = 50;

/// `ReservoirDownsampler` (the `expectFewOverflows == false` flavour used by MutectDownsampler), one-shot use.
pub fn reservoir_downsample<T>(items: impl Iterator<Item = T>, target_sample_size: usize, rng: &mut JavaRandom) -> Vec<T> {
    let mut reservoir: Vec<T> = Vec::with_capacity(target_sample_size);
    let mut total_reads_seen: i32 = 0;
    for it in items {
        total_reads_seen += 1;
        if total_reads_seen as usize <= target_sample_size {
            reservoir.push(it);
        } else {
            let random_slot = rng.next_int(total_reads_seen) as usize;
            if random_slot < target_sample_size { reservoir[random_slot] = it; }
        }
    }
    reservoir
}

/// What the downsampler needs to know about a read.
pub trait Downsampled {
    fn ds_tid(&self) -> i32;
    fn ds_start(&self) -> i64;
    fn ds_mapq(&self) -> u8;
}
impl Downsampled for Read {
    #[inline] fn ds_tid(&self) -> i32 { self.tid }
    #[inline] fn ds_start(&self) -> i64 { self.start }
    #[inline] fn ds_mapq(&self) -> u8 { self.mapq }
}

/// Port of `MutectDownsampler`.
pub struct MutectDownsampler<T: Downsampled = Read> {
    max_suspicious_reads_per_stride: i64,
    stride: i64,
    max_coverage: i64,
    reject_all_reads_in_stride: bool,
    suspicious_read_count: i64,
    pending_reads: Vec<T>,
    finalized_reads: Vec<T>,
    /// (tid, start) of firstReadInStride
    first_read_in_stride: Option<(i32, i64)>,
    /// number of reads dropped so far
    pub discarded: u64,
}

impl<T: Downsampled> MutectDownsampler<T> {
    pub fn new(max_reads_per_alignment_start: i32, max_suspicious_reads_per_alignment_start: i32, stride: i32) -> Self {
        MutectDownsampler {
            max_coverage: if max_reads_per_alignment_start <= 0 { i64::MAX } else { max_reads_per_alignment_start as i64 * stride as i64 },
            stride: stride as i64,
            max_suspicious_reads_per_stride: if max_suspicious_reads_per_alignment_start <= 0 { i64::MAX } else { stride as i64 * max_suspicious_reads_per_alignment_start as i64 },
            reject_all_reads_in_stride: false,
            suspicious_read_count: 0,
            pending_reads: Vec::new(),
            finalized_reads: Vec::new(),
            first_read_in_stride: None,
            discarded: 0,
        }
    }

    /// `submit`. (All reads reaching the downsampler are mapped, so the "no assigned position" branch is moot.)
    pub fn submit(&mut self, new_read: T, rng: &mut JavaRandom) {
        self.handle_positional_change(&new_read, rng);
        if self.reject_all_reads_in_stride { self.discarded += 1; return; }
        if new_read.ds_mapq() <= SUSPICIOUS_MAPPING_QUALITY { self.suspicious_read_count += 1; }
        self.reject_all_reads_in_stride |= self.suspicious_read_count >= self.max_suspicious_reads_per_stride;
        self.pending_reads.push(new_read);
    }

    fn handle_positional_change(&mut self, new_read: &T, rng: &mut JavaRandom) {
        match self.first_read_in_stride {
            None => self.first_read_in_stride = Some((new_read.ds_tid(), new_read.ds_start())),
            Some((tid, start)) => {
                let new_contig = new_read.ds_tid() != tid;
                let new_stride = new_contig || new_read.ds_start() >= start + self.stride;
                if new_stride {
                    self.finalize_pending_reads(rng);
                    self.first_read_in_stride = Some((new_read.ds_tid(), new_read.ds_start()));
                    self.reject_all_reads_in_stride = false;
                    self.suspicious_read_count = 0;
                }
            }
        }
    }

    fn finalize_pending_reads(&mut self, rng: &mut JavaRandom) {
        let n = self.pending_reads.len();
        if !self.reject_all_reads_in_stride {
            if n as i64 <= self.max_coverage {
                self.finalized_reads.append(&mut self.pending_reads);
            } else {
                let mut kept = reservoir_downsample(self.pending_reads.drain(..).filter(|r| r.ds_mapq() > SUSPICIOUS_MAPPING_QUALITY), self.max_coverage as usize, rng);
                if self.stride > 1 { kept.sort_by_key(|r| r.ds_start()); } // stable, like Collections.sort
                self.discarded += (n - kept.len()) as u64;
                self.finalized_reads.append(&mut kept);
            }
        } else {
            self.discarded += n as u64;
        }
        self.pending_reads.clear();
    }

    pub fn has_finalized_items(&self) -> bool { !self.finalized_reads.is_empty() }

    /// `consumeFinalizedItems` (stable sort by assigned start)
    pub fn consume_finalized_items(&mut self) -> Vec<T> {
        self.finalized_reads.sort_by_key(|r| r.ds_start());
        std::mem::take(&mut self.finalized_reads)
    }

    pub fn signal_end_of_input(&mut self, rng: &mut JavaRandom) { self.finalize_pending_reads(rng); }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn java_random_reservoir() {
        // ground truth from Java: see tests in local_util (JavaRandom) - here only the reservoir mechanics
        let mut rng = JavaRandom::gatk();
        let out = reservoir_downsample(0..10, 3, &mut rng);
        // Java: new ReservoirDownsampler(3) fed 10 items with Utils.getRandomGenerator() freshly seeded
        assert_eq!(out.len(), 3);
    }
}

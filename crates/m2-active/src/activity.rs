//! `ActivityProfile` + `BandPassActivityProfile` (GATK utils/activityprofile).
//!
//! The state list always covers consecutive positions, so it is stored as a deque of probabilities plus the
//! position of its first element. Mutect2's `isActive` only ever produces `ActivityProfileState.Type.NONE`
//! states, so the HIGH_QUALITY_SOFT_CLIPS branch of `ActivityProfile.processState` is not ported.

use m2_core::types::Loc;
use std::collections::VecDeque;

/// `BandPassActivityProfile.MAX_FILTER_SIZE`
pub const MAX_FILTER_SIZE: usize = 50;
/// `BandPassActivityProfile.DEFAULT_SIGMA`
pub const DEFAULT_SIGMA: f64 = 17.0;
const MIN_PROB_TO_KEEP_IN_FILTER: f64 = 1e-5;

/// A region popped off the profile (before reads are attached).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ProfileRegion { pub loc: Loc, pub is_active: bool }

/// `BandPassActivityProfile.makeKernel`
pub fn make_kernel(filter_size: usize, sigma: f64) -> Vec<f64> {
    let band_size = 2 * filter_size + 1;
    let root_two_pi = (2.0 * std::f64::consts::PI).sqrt();
    let mean = filter_size as f64;
    // MathUtils.normalDistribution(mean, sd, x)
    let mut kernel: Vec<f64> = (0..band_size).map(|i| { let x = i as f64; (-(x - mean) * (x - mean) / (2.0 * sigma * sigma)).exp() / (sigma * root_two_pi) }).collect();
    // MathUtils.normalizeSumToOne
    let mut sum = 0.0;
    for v in &kernel { sum += *v; }
    for v in kernel.iter_mut() { *v /= sum; }
    kernel
}

/// `BandPassActivityProfile.determineFilterSize`
pub fn determine_filter_size(kernel: &[f64], min_prob_to_keep_in_filter: f64) -> usize {
    let middle = (kernel.len() - 1) / 2;
    let mut filter_end = middle;
    while filter_end > 0 {
        if kernel[filter_end - 1] < min_prob_to_keep_in_filter { break; }
        filter_end -= 1;
    }
    middle - filter_end
}

/// Band-pass (Gaussian smoothed) activity profile of one contig.
pub struct BandPassActivityProfile {
    probs: VecDeque<f64>,
    /// `regionStartLoc` / `regionStopLoc` (positions); meaningful only while `has_region`
    region_start: i64,
    region_stop: i64,
    has_region: bool,
    tid: i32,
    contig_length: i64,
    max_prob_propagation_distance: usize,
    active_prob_threshold: f64,
    filter_size: usize,
    gaussian_kernel: Vec<f64>,
    /// `maxRegionSize` the caller will pass to `pop_ready_assembly_regions` (used by the empty-locus shortcut)
    max_region_size_hint: usize,
}

impl BandPassActivityProfile {
    /// `new BandPassActivityProfile(maxProbPropagationDistance, activeProbThreshold, MAX_FILTER_SIZE, DEFAULT_SIGMA, header)`
    pub fn new(max_prob_propagation_distance: usize, active_prob_threshold: f64, max_region_size: usize, tid: i32, contig_length: i64) -> Self {
        let full = make_kernel(MAX_FILTER_SIZE, DEFAULT_SIGMA);
        let filter_size = determine_filter_size(&full, MIN_PROB_TO_KEEP_IN_FILTER);
        BandPassActivityProfile {
            probs: VecDeque::new(), region_start: 0, region_stop: 0, has_region: false, tid, contig_length,
            max_prob_propagation_distance, active_prob_threshold, filter_size, gaussian_kernel: make_kernel(filter_size, DEFAULT_SIGMA), max_region_size_hint: max_region_size,
        }
    }
    pub fn filter_size(&self) -> usize { self.filter_size }
    pub fn kernel(&self) -> &[f64] { &self.gaussian_kernel }
    pub fn is_empty(&self) -> bool { self.probs.is_empty() }
    pub fn size(&self) -> usize { self.probs.len() }
    /// `getEnd()`: position of the last locus added
    pub fn end(&self) -> i64 { self.region_stop }
    /// `BandPassActivityProfile.getMaxProbPropagationDistance`
    fn total_max_prob_propagation_distance(&self) -> usize { self.max_prob_propagation_distance + self.filter_size }

    /// `ActivityProfile.add` with `BandPassActivityProfile.processState` (state type NONE).
    pub fn add(&mut self, pos: i64, active_prob: f64) {
        if !self.has_region {
            self.region_start = pos;
            self.region_stop = pos;
            self.has_region = true;
        } else {
            debug_assert_eq!(self.region_stop, pos - 1, "Bad add call to ActivityProfile: loc not immediately after last loc");
            self.region_stop = pos;
        }
        if active_prob > 0.0 {
            let fs = self.filter_size as i64;
            for i in -fs..=fs {
                let p = pos + i;
                if p < 1 || p > self.contig_length { continue; } // getLocForOffset == null
                self.incorporate_single_state(p, active_prob * self.gaussian_kernel[(i + fs) as usize]);
            }
        } else {
            self.incorporate_single_state(pos, active_prob);
        }
    }

    /// Equivalent of calling `add(pos, 0.0)` for `n` consecutive positions starting at `pos`
    /// (only valid while no region can be popped in between; see `loci_until_possible_pop`).
    pub fn add_zeros(&mut self, pos: i64, n: i64) {
        debug_assert!(n > 0);
        if !self.has_region {
            self.region_start = pos;
            self.has_region = true;
        } else {
            debug_assert_eq!(self.region_stop, pos - 1);
        }
        self.region_stop = pos + n - 1;
        let needed = (self.region_stop - self.region_start + 1) as usize;
        if self.probs.len() < needed { self.probs.resize(needed, 0.0); }
    }

    /// Number of further consecutive zero-probability loci that can be added before a non-forced
    /// `pop_ready_assembly_regions` call could return a region (0 if it could right now).
    pub fn loci_until_possible_pop(&self) -> i64 {
        let thr = self.max_region_size_hint + self.total_max_prob_propagation_distance();
        if self.probs.len() >= thr { return 0; }
        let span = if self.has_region { self.region_stop - self.region_start + 1 } else { 0 };
        thr as i64 - span
    }

    #[inline]
    fn incorporate_single_state(&mut self, pos: i64, prob: f64) {
        let position = pos - self.region_start;
        if position >= 0 {
            let position = position as usize;
            if position < self.probs.len() {
                self.probs[position] += prob;
            } else {
                debug_assert_eq!(position, self.probs.len(), "Must add state contiguous to existing states");
                self.probs.push_back(prob);
            }
        }
    }

    /// `popReadyAssemblyRegions`
    pub fn pop_ready_assembly_regions(&mut self, min_region_size: usize, max_region_size: usize, force_conversion: bool, out: &mut VecDeque<ProfileRegion>) {
        while let Some(r) = self.pop_next_ready_assembly_region(min_region_size, max_region_size, force_conversion) { out.push_back(r); }
    }

    fn pop_next_ready_assembly_region(&mut self, min_region_size: usize, max_region_size: usize, force_conversion: bool) -> Option<ProfileRegion> {
        if self.probs.is_empty() { return None; }
        if force_conversion {
            // trim away the states propagated beyond the last locus actually added
            let span = (self.region_stop - self.region_start + 1) as usize;
            self.probs.truncate(span);
        }
        let is_active_region = self.probs[0] > self.active_prob_threshold;
        let offset_of_next_region_end = self.find_end_of_region(is_active_region, min_region_size, max_region_size, force_conversion)?;
        let first_pos = self.region_start;
        self.probs.drain(0..=offset_of_next_region_end);
        if self.probs.is_empty() { self.has_region = false; } else { self.region_start = first_pos + offset_of_next_region_end as i64 + 1; }
        Some(ProfileRegion { loc: Loc::new(self.tid, first_pos, first_pos + offset_of_next_region_end as i64), is_active: is_active_region })
    }

    /// `findEndOfRegion`; `None` is Java's -1
    fn find_end_of_region(&self, is_active_region: bool, min_region_size: usize, max_region_size: usize, force_conversion: bool) -> Option<usize> {
        debug_assert_eq!(max_region_size, self.max_region_size_hint);
        if !force_conversion && self.probs.len() < max_region_size + self.total_max_prob_propagation_distance() { return None; }
        let mut end_of_active_region = self.find_first_activity_boundary(is_active_region, max_region_size);
        if is_active_region && end_of_active_region == max_region_size {
            end_of_active_region = self.find_best_cut_site(end_of_active_region, min_region_size);
        }
        // Java returns endOfActiveRegion - 1; endOfActiveRegion >= 1 because state 0 defines isActiveRegion
        end_of_active_region.checked_sub(1)
    }

    fn find_best_cut_site(&self, end_of_active_region: usize, min_region_size: usize) -> usize {
        let mut min_i = end_of_active_region - 1;
        let mut min_p = f64::MAX;
        let mut i = min_i as i64;
        while i >= min_region_size as i64 - 1 {
            let cur = self.probs[i as usize];
            if cur < min_p && self.is_minimum(i as usize) { min_p = cur; min_i = i as usize; }
            i -= 1;
        }
        min_i + 1
    }

    fn find_first_activity_boundary(&self, is_active_region: bool, max_region_size: usize) -> usize {
        let limit = self.probs.len().min(max_region_size);
        let threshold = self.active_prob_threshold;
        self.probs.iter().take(limit).position(|&p| (p > threshold) != is_active_region).unwrap_or(limit)
    }

    fn is_minimum(&self, index: usize) -> bool {
        if index == self.probs.len() - 1 { false }
        else if index < 1 { false }
        else { let p = self.probs[index]; p <= self.probs[index + 1] && p < self.probs[index - 1] }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn kernel_matches_gatk() {
        let p = BandPassActivityProfile::new(50, 0.002, 300, 0, 1_000_000);
        // BandPassActivityProfile(50, 0.002, 50, 17.0, header): getFilteredSize() == 50, getBandSize() == 101 (jshell)
        assert_eq!(p.filter_size(), 50);
        assert_eq!(p.kernel().len(), 101);
        // tests/data/kernel_truth.txt: Double.doubleToLongBits of BandPassActivityProfile.getKernel() (reflection, GATK 4.6.1.0)
        let truth: Vec<u64> = include_str!("../tests/data/kernel_truth.txt").lines().map(|l| l.trim().parse::<i64>().unwrap() as u64).collect();
        let got: Vec<u64> = p.kernel().iter().map(|v| v.to_bits()).collect();
        assert_eq!(got, truth, "kernel must be bit-identical to Java");
    }
    #[test]
    fn inactive_regions_are_cut_at_max_size() {
        let mut p = BandPassActivityProfile::new(50, 0.002, 300, 0, 1_000_000);
        let mut out = VecDeque::new();
        for pos in 1..=1000 {
            if !p.is_empty() { p.pop_ready_assembly_regions(50, 300, false, &mut out); }
            p.add(pos, 0.0);
        }
        p.pop_ready_assembly_regions(50, 300, true, &mut out);
        let v: Vec<_> = out.iter().map(|r| (r.loc.start, r.loc.end, r.is_active)).collect();
        assert_eq!(v, vec![(1, 300, false), (301, 600, false), (601, 900, false), (901, 1000, false)]);
    }
}

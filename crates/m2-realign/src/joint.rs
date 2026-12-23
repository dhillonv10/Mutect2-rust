//! `RealignmentEngine.realign` / `findJointAlignments` and the filtering decision of
//! `FilterAlignmentArtifacts.apply`.
use m2_bwa::BwaMemAlignment;

/// `RealignmentEngine.realign`'s post-filter: mapped alignments; if there is more than one, only those on
/// regular (non-alt) contigs.
pub fn keep_realignments(alignments: Vec<BwaMemAlignment>, number_of_regular_contigs: i32) -> Vec<BwaMemAlignment> {
    let mapped: Vec<BwaMemAlignment> = alignments.into_iter().filter(|a| a.ref_id >= 0).collect();
    if mapped.len() == 1 {
        mapped
    } else {
        mapped.into_iter().filter(|a| a.ref_id < number_of_regular_contigs).collect()
    }
}

fn is_reverse(a: &BwaMemAlignment) -> bool {
    a.sam_flag & 0x10 != 0
}

/// One joint alignment: for every unitig (in the order of `sorted_unitigs`) the index of the chosen alignment.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct JointAlignment {
    pub ref_id_of_first: i32,
    pub score: i32,
    pub mismatches: i32,
}

/// `RealignmentEngine.findJointAlignments`: all sets of same-strand alignments, one per unitig, that lie within
/// `max_reasonable_fragment_length` of an alignment of the unitig with the fewest alignments.
///
/// GATK collects the result in a `HashSet` of lists of objects with identity hash codes and takes "the best
/// overlapping alignment" from a `HashSet` too, so its order among equal-score candidates changes from run to run;
/// here candidates keep the order of the BWA output.
pub fn find_joint_alignments(mut all: Vec<Vec<BwaMemAlignment>>, max_reasonable_fragment_length: i32) -> Vec<JointAlignment> {
    let summarize = |parts: &[&BwaMemAlignment]| JointAlignment {
        ref_id_of_first: parts[0].ref_id,
        score: parts.iter().map(|a| a.aligner_score).sum(),
        mismatches: parts.iter().map(|a| a.n_mismatches).sum(),
    };
    if all.is_empty() {
        return Vec::new();
    } else if all.len() == 1 {
        return all[0].iter().map(|a| summarize(&[a])).collect();
    }
    // Collections.sort(.., comparingInt(List::size)) is stable
    all.sort_by_key(|l| l.len());
    // OverlapDetector(-max/2, -max/2): stored and query intervals are both widened by max/2 on each side
    let half = (max_reasonable_fragment_length / 2) as i64;
    let overlaps = |a: &BwaMemAlignment, b: &BwaMemAlignment| {
        let (a_start, a_end) = (a.ref_start as i64 + 1 - half, a.ref_end as i64 + half);
        let (b_start, b_end) = (b.ref_start as i64 + 1 - half, b.ref_end as i64 + half);
        // htsjdk drops intervals that become empty (possible only with a negative fragment length)
        a.ref_id == b.ref_id && a_start <= a_end && b_start <= b_end && a_start <= b_end && b_start <= a_end
    };
    let mut seen: Vec<Vec<usize>> = Vec::new();
    let mut result = Vec::new();
    for alignment in &all[0] {
        let strand = is_reverse(alignment);
        let mut chosen: Vec<usize> = Vec::with_capacity(all.len());
        for unitig_alignments in &all {
            // max by aligner score among the same-strand overlaps; the first one wins ties
            let mut best: Option<usize> = None;
            for (i, a) in unitig_alignments.iter().enumerate() {
                if is_reverse(a) == strand && overlaps(a, alignment) && best.is_none_or(|b| a.aligner_score > unitig_alignments[b].aligner_score) {
                    best = Some(i);
                }
            }
            match best {
                Some(b) => chosen.push(b),
                None => break,
            }
        }
        if chosen.len() != all.len() || seen.contains(&chosen) {
            continue;
        }
        let parts: Vec<&BwaMemAlignment> = chosen.iter().zip(&all).map(|(&i, l)| &l[i]).collect();
        result.push(summarize(&parts));
        seen.push(chosen);
    }
    result
}

/// What `FilterAlignmentArtifacts.apply` derives from the realignments of one variant's unitigs.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Verdict {
    /// `NALIGNS`
    pub joint_alignment_count: usize,
    /// `ALIGN_DIFF`, when there are at least two joint alignments and the best is on the variant's contig
    pub score_difference: Option<i32>,
    /// the `alignment` filter
    pub is_artifact: bool,
}

pub fn judge(mut joint: Vec<JointAlignment>, variant_contig_index: i32, total_bases: usize, min_aligner_score_difference_per_base: f64, min_mismatch_difference_per_base: f64) -> Verdict {
    let joint_alignment_count = joint.len();
    // sort(comparingInt(score).reversed()) is stable
    joint.sort_by(|a, b| b.score.cmp(&a.score));
    let mut verdict = Verdict { joint_alignment_count, score_difference: None, is_artifact: false };
    if !joint.is_empty() && joint[0].ref_id_of_first != variant_contig_index {
        // best mapping to another contig
        verdict.is_artifact = true;
    } else if joint.len() > 1 {
        let score_diff = joint[0].score - joint[1].score;
        let mismatch_diff = joint[1].mismatches - joint[0].mismatches;
        verdict.score_difference = Some(score_diff);
        let total = total_bases as f64;
        verdict.is_artifact = (score_diff as f64 / total) < min_aligner_score_difference_per_base && (mismatch_diff as f64 / total) < min_mismatch_difference_per_base;
    }
    verdict
}

#[cfg(test)]
mod tests {
    use super::*;

    fn aln(ref_id: i32, start: i32, len: i32, score: i32, nm: i32, reverse: bool) -> BwaMemAlignment {
        BwaMemAlignment {
            sam_flag: if reverse { 16 } else { 0 },
            ref_id,
            ref_start: start,
            ref_end: start + len,
            seq_start: 0,
            seq_end: len,
            map_qual: 60,
            n_mismatches: nm,
            aligner_score: score,
            suboptimal_score: 0,
            cigar: format!("{len}M"),
            md_tag: None,
            xa_tag: None,
            mate_ref_id: -1,
            mate_ref_start: -1,
            template_len: 0,
        }
    }

    #[test]
    fn single_unitig_gives_one_joint_alignment_per_alignment() {
        let j = find_joint_alignments(vec![vec![aln(0, 100, 50, 50, 0, false), aln(1, 5, 50, 45, 1, true)]], 100_000);
        assert_eq!(j.len(), 2);
        let v = judge(j, 0, 50, 0.2, 0.02);
        assert_eq!(v, Verdict { joint_alignment_count: 2, score_difference: Some(5), is_artifact: false });
        // 5/50 = 0.1 < 0.2 but the mismatch difference 1/50 = 0.02 is not < 0.02; with a stricter mismatch test it is filtered
        let j = find_joint_alignments(vec![vec![aln(0, 100, 50, 50, 0, false), aln(1, 5, 50, 45, 1, true)]], 100_000);
        assert!(judge(j, 0, 50, 0.2, 0.05).is_artifact);
    }

    #[test]
    fn best_alignment_on_another_contig_is_an_artifact() {
        let j = find_joint_alignments(vec![vec![aln(1, 5, 50, 50, 0, true)]], 100_000);
        assert_eq!(judge(j, 0, 50, 0.2, 0.02), Verdict { joint_alignment_count: 1, score_difference: None, is_artifact: true });
    }

    #[test]
    fn two_unitigs_need_nearby_same_strand_partners() {
        let u1 = vec![aln(0, 1000, 50, 50, 0, false), aln(0, 900_000, 50, 48, 0, false), aln(1, 1000, 50, 47, 0, false)];
        let u2 = vec![aln(0, 1400, 40, 40, 0, false), aln(0, 900_300, 40, 30, 2, true)];
        // sorted by size: u2 first; its reverse-strand alignment has no same-strand partner in u1
        let j = find_joint_alignments(vec![u1.clone(), u2.clone()], 1000);
        assert_eq!(j, vec![JointAlignment { ref_id_of_first: 0, score: 90, mismatches: 0 }]);
        // nothing is close enough with a tiny fragment length
        assert!(find_joint_alignments(vec![u1, u2], 100).is_empty());
    }

    #[test]
    fn realign_keeps_a_single_alt_contig_hit() {
        assert_eq!(keep_realignments(vec![aln(7, 1, 40, 40, 0, false)], 5).len(), 1);
        assert_eq!(keep_realignments(vec![aln(7, 1, 40, 40, 0, false), aln(2, 1, 40, 40, 0, false)], 5).len(), 1);
        assert_eq!(keep_realignments(vec![aln(7, 1, 40, 40, 0, false), aln(8, 1, 40, 40, 0, false)], 5).len(), 0);
    }
}

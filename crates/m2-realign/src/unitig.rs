//! `FilterAlignmentArtifacts.getUnitigs`: consensus sequences of the pileups of the region's reads
//! (`LocusIteratorByState` without downsampling, deletions included, `N` operators excluded).
use m2_active::local_util::{get_adaptor_boundary, is_base_inside_adaptor, simple_base_to_base_index};
use m2_core::types::{CigarOp, Read};

/// `FilterAlignmentArtifacts.MIN_UNITIG_LENGTH`: unitigs must be longer than this.
pub const MIN_UNITIG_LENGTH: usize = 30;

#[derive(Default, Clone)]
struct Locus {
    /// pileup size (deletion elements included)
    size: u32,
    deletions: u32,
    counts: [u32; 4],
    /// `getBasesOfImmediatelyFollowingInsertion` of the elements that have one: distinct strings in first-seen order
    insertions: Vec<(Vec<u8>, u32)>,
    n_insertions: u32,
}

fn java_string_hash(s: &[u8]) -> i32 {
    s.iter().fold(0i32, |h, &b| h.wrapping_mul(31).wrapping_add(b as i32))
}

/// The entry of a Guava `HashMultiset<String>` that `Multisets.copyHighestCountFirst(..).entrySet().iterator().next()`
/// returns: highest count, ties in the iteration order of the backing `java.util.HashMap` (bucket index, then
/// insertion order within a bucket).
fn highest_count_first(entries: &[(Vec<u8>, u32)]) -> &[u8] {
    let mut capacity = 16usize;
    while entries.len() * 4 > capacity * 3 {
        capacity *= 2;
    }
    let mut order: Vec<(usize, usize)> = entries
        .iter()
        .enumerate()
        .map(|(i, (s, _))| {
            let h = java_string_hash(s) as u32;
            (((h ^ (h >> 16)) as usize) & (capacity - 1), i)
        })
        .collect();
    order.sort();
    let mut best = order[0].1;
    for &(_, i) in &order[1..] {
        if entries[i].1 > entries[best].1 {
            best = i;
        }
    }
    &entries[best].0
}

/// Unitigs of reads sorted by coordinate (the finalized reads of the region), in genomic order; only those
/// longer than [`MIN_UNITIG_LENGTH`].
pub fn get_unitigs(reads: &[Read]) -> Vec<Vec<u8>> {
    if reads.is_empty() {
        return Vec::new();
    }
    let first = reads.iter().map(|r| r.start).min().unwrap();
    let last = reads.iter().map(|r| r.end()).max().unwrap();
    if last < first {
        return Vec::new();
    }
    let mut loci: Vec<Locus> = vec![Locus::default(); (last - first + 1) as usize];
    // pileup order: samples in (sorted) sample order, reads of a sample in arrival order
    let mut order: Vec<usize> = (0..reads.len()).collect();
    order.sort_by_key(|&i| reads[i].sample);
    for &ri in &order {
        let read = &reads[ri];
        let boundary = get_adaptor_boundary(read);
        let mut pos = read.start;
        let mut offset: i64 = -1; // read offset of the last consumed base
        for (ci, e) in read.cigar.iter().enumerate() {
            let len = e.len as i64;
            match e.op {
                CigarOp::M | CigarOp::Eq | CigarOp::X | CigarOp::D => {
                    let is_deletion = e.op == CigarOp::D;
                    for k in 0..len {
                        if !is_deletion {
                            offset += 1;
                        }
                        let p = pos + k;
                        if is_base_inside_adaptor(read, boundary, p) {
                            continue;
                        }
                        let locus = &mut loci[(p - first) as usize];
                        locus.size += 1;
                        if is_deletion {
                            locus.deletions += 1;
                        } else {
                            let idx = simple_base_to_base_index(read.bases[offset as usize]);
                            if idx >= 0 {
                                locus.counts[idx as usize] += 1;
                            }
                        }
                        if k == len - 1 {
                            // PileupElement.getNextIndelCigarElement
                            let next_on_genome = read.cigar[ci + 1..].iter().find(|x| matches!(x.op, CigarOp::M | CigarOp::Eq | CigarOp::X | CigarOp::D));
                            let before_deletion_start = !is_deletion && next_on_genome.is_some_and(|x| x.op == CigarOp::D);
                            if !before_deletion_start {
                                if let Some(next) = read.cigar.get(ci + 1).filter(|x| x.op == CigarOp::I) {
                                    let from = (offset + 1) as usize;
                                    let to = (from + next.len as usize).min(read.bases.len());
                                    let ins = read.bases[from..to].to_vec();
                                    locus.n_insertions += 1;
                                    match locus.insertions.iter_mut().find(|(s, _)| *s == ins) {
                                        Some(entry) => entry.1 += 1,
                                        None => locus.insertions.push((ins, 1)),
                                    }
                                }
                            }
                        }
                    }
                    pos += len;
                }
                CigarOp::N => pos += len,
                CigarOp::I | CigarOp::S => offset += len,
                _ => {}
            }
        }
    }

    let mut unitigs: Vec<Vec<u8>> = Vec::new();
    let mut last_covered_locus = i64::MIN;
    for (i, locus) in loci.iter().enumerate() {
        if locus.size == 0 {
            continue;
        }
        let current = first + i as i64;
        if last_covered_locus == i64::MIN || current != last_covered_locus + 1 {
            unitigs.push(Vec::new());
        }
        last_covered_locus = current;
        let unitig = unitigs.last_mut().unwrap();
        // integer division as in Java: a pileup of one element never contributes a base
        if locus.deletions < locus.size / 2 {
            let mut max_index = 0;
            for b in 1..4 {
                if locus.counts[b] > locus.counts[max_index] {
                    max_index = b;
                }
            }
            unitig.push(b"ACGT"[max_index]);
            if locus.n_insertions > locus.size / 2 {
                unitig.extend_from_slice(highest_count_first(&locus.insertions));
            }
        }
    }
    unitigs.retain(|u| u.len() > MIN_UNITIG_LENGTH);
    unitigs
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hash_map_order_breaks_ties() {
        // "AC".hashCode() = 2082, "T".hashCode() = 84: buckets 2 and 4 of a 16-slot table
        let e = vec![(b"T".to_vec(), 2), (b"AC".to_vec(), 2)];
        assert_eq!(highest_count_first(&e), b"AC");
        let e = vec![(b"T".to_vec(), 3), (b"AC".to_vec(), 2)];
        assert_eq!(highest_count_first(&e), b"T");
    }
}

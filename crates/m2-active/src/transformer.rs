//! Post-filter read transformer of Mutect2: `PalindromeArtifactClipReadTransformer`
//! (`Mutect2Engine.makeStandardMutect2PostFilterReadTransformer`; ON by default because
//! `--ignore-itr-artifacts` defaults to false). The pre-filter transformer is the identity.

use crate::local_util::*;
use m2_core::types::*;

/// `PalindromeArtifactClipReadTransformer.MIN_FRACTION_OF_MATCHING_BASES`
pub const MIN_FRACTION_OF_MATCHING_BASES: f64 = 0.9;

/// `PalindromeArtifactClipReadTransformer.apply`. `contig` holds the normalised reference bases of the read's
/// contig (index 0 = position 1). Returns true if the read was hard-clipped (in place).
pub fn palindrome_artifact_clip(read: &mut Read, contig: &[u8], min_palindrome_size: usize) -> bool {
    let adaptor_boundary = get_adaptor_boundary(read);
    if !read.is_proper_pair() || adaptor_boundary == CANNOT_COMPUTE_ADAPTOR_BOUNDARY { return false; }
    let (Some(first), Some(last)) = (read.cigar.first().copied(), read.cigar.last().copied()) else { return false };
    let upstream = read.tlen > 0; // readIsUpstreamOfMate
    if (upstream && first.op != CigarOp::S && first.op != CigarOp::I) || (!upstream && last.op != CigarOp::S && last.op != CigarOp::I) { return false; }
    let potential = if upstream { first.len } else { last.len } as i64;
    let len = read.bases.len() as i64;
    let num_bases_to_compare = (potential + min_palindrome_size as i64).min(len);
    let ref_start = if upstream { adaptor_boundary - num_bases_to_compare } else { adaptor_boundary + 1 };
    let ref_end = if upstream { adaptor_boundary - 1 } else { adaptor_boundary + num_bases_to_compare };
    if ref_start < 1 || ref_end > contig.len() as i64 { return false; }
    if (upstream && ref_start < read.start) || (!upstream && read.end() < ref_end) { return false; }
    let mut num_match = 0i64;
    let mut read_index = if upstream { num_bases_to_compare - 1 } else { len - 1 };
    for p in ref_start..=ref_end {
        // Java would throw (ArrayIndexOutOfBounds) on a negative index; cannot happen since #bases <= read length
        if read_index >= 0 && get_complement(contig[(p - 1) as usize]) == read.bases[read_index as usize] { num_match += 1; }
        read_index -= 1;
    }
    if (num_match as f64) / (num_bases_to_compare as f64) >= MIN_FRACTION_OF_MATCHING_BASES {
        // ReadClipper.clipRead(HARDCLIP_BASES) with ClippingOp(0, potential-1) resp. (len-potential, len-1)
        if potential >= len { return false; } // would produce an empty read; impossible after the read filters
        let (copy_start, new_len) = if upstream { (potential as usize, (len - potential) as usize) } else { (0usize, (len - potential) as usize) };
        let slice = |v: &mut Vec<u8>| { *v = v[copy_start..copy_start + new_len].to_vec(); };
        slice(&mut read.bases);
        slice(&mut read.quals);
        if read.base_ins_quals.is_some() && read.base_del_quals.is_some() { // ReadUtils.hasBaseIndelQualities
            slice(read.base_ins_quals.as_mut().unwrap());
            slice(read.base_del_quals.as_mut().unwrap());
        }
        // CigarUtils.clipCigar(cigar, start, stop, H): the leading/trailing S or I element is clipped entirely and
        // becomes a hard clip. (GoodCigarReadFilter guarantees no deletion is adjacent to it and there is no
        // pre-existing hard clip outside it, so no further CigarBuilder normalisation can trigger.)
        // alignmentStartShift is 0 because S and I consume no reference: the start does not move.
        let idx = if upstream { 0 } else { read.cigar.len() - 1 };
        read.cigar[idx].op = CigarOp::H;
        true
    } else {
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn mk(start: i64, cigar: &str, bases: &[u8], flags: u16, mate_start: i64, tlen: i32) -> Read {
        Read { name: "r".into(), flags, tid: 0, start, mapq: 60, cigar: cigar_from_str(cigar), bases: bases.to_vec(), quals: vec![30; bases.len()],
               mate_tid: 0, mate_start, tlen, sample: 0, read_group: 0, base_ins_quals: None, base_del_quals: None, id: 0, _reserved: () }
    }
    #[test]
    fn clips_palindrome() {
        // reference: positions 1..; read on forward strand (upstream of mate), leading soft clip that is the
        // reverse complement of the reference just before the adaptor boundary
        let mut contig = vec![b'A'; 200];
        // adaptor boundary = start + |tlen| = 50 + 40 = 90; compare 8 bases: ref[82..89]
        let refseg = b"ACGGTCAT";
        contig[81..89].copy_from_slice(refseg);
        // read bases[7..0] must equal complement of ref[82..89] in order => bases[i] = comp(ref[82 + 7 - i])
        let mut bases = vec![b'A'; 30];
        for i in 0..8 { bases[i] = get_complement(refseg[7 - i]); }
        let flags = flag::PAIRED | flag::PROPER_PAIR | flag::MATE_REVERSE | flag::FIRST;
        let mut r = mk(50, "3S27M", &bases, flags, 60, 40);
        assert!(palindrome_artifact_clip(&mut r, &contig, 5));
        assert_eq!(cigar_to_string(&r.cigar), "3H27M");
        assert_eq!(r.bases.len(), 27);
        assert_eq!(r.start, 50);
        let mut r2 = mk(50, "30M", &bases, flags, 60, 40);
        assert!(!palindrome_artifact_clip(&mut r2, &contig, 5));
    }
}

//! `RealignmentEngine.supportsVariant`.
use m2_core::read_utils::{get_read_index_for_reference_coordinate_read, READ_INDEX_NOT_FOUND};
use m2_core::types::{CigarOp, Read};
use m2_filter::vcf::{is_symbolic, Record};

/// `Allele.length()`: 0 for symbolic alleles.
fn allele_length(a: &str) -> usize {
    if is_symbolic(a) {
        0
    } else {
        a.len()
    }
}

/// Whether `read` shows the variant: for SNVs/MNVs the read bases at the variant start equal an alt allele; for
/// indels the read has an indel (or soft clip) element whose start, measured in cigar-element lengths, is within
/// `indel_start_tolerance` of the variant's offset in the read. A line-by-line port, quirks included (the
/// running position is not advanced while it is within tolerance, and it counts every element's length).
pub fn supports_variant(read: &Read, vc: &Record, indel_start_tolerance: i32) -> bool {
    let (offset, op) = get_read_index_for_reference_coordinate_read(read, vc.pos);
    if offset == READ_INDEX_NOT_FOUND {
        return false;
    } else if vc.is_snp() && op == Some(CigarOp::D) {
        return false;
    }
    let variant_position_in_read = offset as i64;
    let reference_length = allele_length(vc.reference());
    for allele in vc.alt_alleles() {
        let len = allele_length(allele);
        if len == reference_length {
            // Allele.basesMatch: false for symbolic alleles, else exact byte equality
            let from = variant_position_in_read as usize;
            let to = (from + len).min(read.bases.len());
            if !is_symbolic(allele) && from <= to && allele.as_bytes() == &read.bases[from..to] {
                return true;
            }
        } else {
            let is_deletion = len < reference_length;
            let mut read_position: i64 = 0;
            for e in &read.cigar {
                if (read_position - variant_position_in_read).abs() <= indel_start_tolerance as i64 {
                    let supports = if is_deletion { matches!(e.op, CigarOp::D | CigarOp::S) } else { matches!(e.op, CigarOp::I | CigarOp::S) };
                    if supports {
                        return true;
                    }
                } else {
                    read_position += e.len as i64;
                }
            }
        }
    }
    false
}

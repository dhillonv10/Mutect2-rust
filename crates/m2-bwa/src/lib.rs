//! BWA-MEM for `FilterAlignmentArtifacts`: the Rust counterpart of GATK's `gatk-bwamem-jni` (`BwaMemIndex`,
//! `BwaMemAligner`, `BwaMemAlignment`) and of `BwaMemIndexImageCreator`.
//!
//! With the (default) `vendored-bwa` feature the same BWA C sources the JNI library is built from (lh3/bwa, branch
//! `Apache2`, commit cb950614) are compiled from `vendor/bwa` and called in process, so the alignments are the ones
//! GATK sees. Without the feature every entry point returns [`BwaError::NotBuilt`]. See NOTES.md.

use std::fmt;

/// `BwaMemAligner.MEM_F_*`
pub const MEM_F_PE: i32 = 0x2;
pub const MEM_F_NOPAIRING: i32 = 0x4;
pub const MEM_F_ALL: i32 = 0x8;
pub const MEM_F_NO_MULTI: i32 = 0x10;
pub const MEM_F_NO_RESCUE: i32 = 0x20;
pub const MEM_F_REF_HDR: i32 = 0x100;
pub const MEM_F_SOFTCLIP: i32 = 0x200;
pub const MEM_F_SMARTPE: i32 = 0x400;
pub const MEM_F_PRIMARY5: i32 = 0x800;

/// The lh3/bwa commit of the vendored sources (`BwaMemIndex.getBWAVersion()`).
pub const BWA_COMMIT: &str = "cb950614ce7217788780b9a8d445c64cd4d8f62e";

#[derive(Debug)]
pub enum BwaError {
    /// the crate was compiled without the `vendored-bwa` feature
    NotBuilt,
    Message(String),
}

impl fmt::Display for BwaError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            BwaError::NotBuilt => write!(f, "this binary was built without BWA-MEM support (cargo feature `bwa` / `vendored-bwa`)"),
            BwaError::Message(m) => write!(f, "{m}"),
        }
    }
}
impl std::error::Error for BwaError {}

/// `BwaMemAlignment`: one alignment of a query, exactly the fields the JNI returns.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BwaMemAlignment {
    pub sam_flag: i32,
    /// index into the image's contig list; -1 when unmapped
    pub ref_id: i32,
    /// 0-based inclusive start on the reference
    pub ref_start: i32,
    /// 0-based exclusive end on the reference
    pub ref_end: i32,
    pub seq_start: i32,
    pub seq_end: i32,
    pub map_qual: i32,
    pub n_mismatches: i32,
    pub aligner_score: i32,
    pub suboptimal_score: i32,
    pub cigar: String,
    pub md_tag: Option<String>,
    pub xa_tag: Option<String>,
    pub mate_ref_id: i32,
    pub mate_ref_start: i32,
    pub template_len: i32,
}

/// `BwaMemIndex.Algorithm`
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IndexAlgorithm {
    Auto,
    Rb2,
    Is,
}

/// Decodes the JNI's flat result buffer (`BwaMemAligner.alignSeqs`).
pub fn decode_alignments(buf: &[i32], n_sequences: usize) -> Vec<Vec<BwaMemAlignment>> {
    const OPS: &[u8; 16] = b"MID?S???????????";
    let mut p = 0usize;
    let next = |p: &mut usize| {
        let v = buf[*p];
        *p += 1;
        v
    };
    let get_tag = |p: &mut usize| -> Option<String> {
        let len = buf[*p] as usize;
        *p += 1;
        if len == 0 {
            return None;
        }
        let words = (len + 3) >> 2;
        let mut bytes = Vec::with_capacity(words * 4);
        for w in &buf[*p..*p + words] {
            bytes.extend_from_slice(&w.to_ne_bytes());
        }
        *p += words;
        bytes.truncate(len);
        Some(String::from_utf8_lossy(&bytes).into_owned())
    };
    let mut all = Vec::with_capacity(n_sequences);
    for _ in 0..n_sequences {
        let n_aligns = next(&mut p);
        let mut alignments = Vec::with_capacity(n_aligns.max(0) as usize);
        for _ in 0..n_aligns {
            let flag_mapq = next(&mut p);
            let flags = ((flag_mapq as u32) >> 16) as i32;
            let map_qual = flag_mapq & 0xff;
            let mut a = BwaMemAlignment {
                sam_flag: flags,
                ref_id: -1,
                ref_start: -1,
                ref_end: -1,
                seq_start: -1,
                seq_end: -1,
                map_qual,
                n_mismatches: 0,
                aligner_score: 0,
                suboptimal_score: 0,
                cigar: String::new(),
                md_tag: None,
                xa_tag: None,
                mate_ref_id: -1,
                mate_ref_start: -1,
                template_len: 0,
            };
            if flags & 0x4 == 0 {
                a.ref_id = next(&mut p);
                a.ref_start = next(&mut p);
                a.n_mismatches = next(&mut p);
                a.aligner_score = next(&mut p);
                a.suboptimal_score = next(&mut p);
                let n_cigar = next(&mut p);
                if n_cigar <= 0 {
                    a.seq_start = 0;
                    a.seq_end = 0;
                    a.ref_end = a.ref_start;
                } else {
                    let (mut ref_len, mut seq_len) = (0i32, 0i32);
                    for i in 0..n_cigar {
                        let len_op = next(&mut p) as u32;
                        let len = (len_op >> 4) as i32;
                        let op = OPS[(len_op & 0xf) as usize];
                        a.cigar.push_str(&len.to_string());
                        a.cigar.push(op as char);
                        if i == 0 {
                            a.seq_start = if op == b'S' { len } else { 0 };
                        }
                        if op == b'M' || op == b'D' {
                            ref_len += len;
                        }
                        if op == b'M' || op == b'I' {
                            seq_len += len;
                        }
                    }
                    a.ref_end = a.ref_start + ref_len;
                    a.seq_end = a.seq_start + seq_len;
                }
                a.md_tag = get_tag(&mut p);
                a.xa_tag = get_tag(&mut p);
            }
            if !(flags & 0x1 == 0 || flags & 0x8 != 0) {
                a.mate_ref_id = next(&mut p);
                a.mate_ref_start = next(&mut p);
                a.template_len = next(&mut p);
            }
            alignments.push(a);
        }
        all.push(alignments);
    }
    all
}

#[cfg(feature = "vendored-bwa")]
mod ffi;
#[cfg(feature = "vendored-bwa")]
pub use ffi::{create_index_image_from_fasta, create_index_image_from_index_files, BwaMemAligner, BwaMemIndex};

#[cfg(not(feature = "vendored-bwa"))]
mod stub;
#[cfg(not(feature = "vendored-bwa"))]
pub use stub::{create_index_image_from_fasta, create_index_image_from_index_files, BwaMemAligner, BwaMemIndex};

/// Whether BWA-MEM was compiled in.
pub const fn available() -> bool {
    cfg!(feature = "vendored-bwa")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decodes_the_bamish_buffer() {
        // one sequence, two alignments: mapped (flag 16, mapq 60, 2 cigar ops 5S95M, MD "95", no XA) and unmapped (flag 4)
        let md = i32::from_ne_bytes(*b"95\0\0");
        let buf = [2, (16 << 16) | 60, 3, 1000, 1, 90, 20, 2, (5 << 4) | 4, (95 << 4), 2, md, 0, 4 << 16];
        let r = decode_alignments(&buf, 1);
        assert_eq!(r.len(), 1);
        let a = &r[0][0];
        assert_eq!((a.sam_flag, a.map_qual, a.ref_id, a.ref_start, a.ref_end), (16, 60, 3, 1000, 1095));
        assert_eq!((a.seq_start, a.seq_end, a.n_mismatches, a.aligner_score, a.suboptimal_score), (5, 100, 1, 90, 20));
        assert_eq!(a.cigar, "5S95M");
        assert_eq!(a.md_tag.as_deref(), Some("95"));
        assert_eq!(a.xa_tag, None);
        assert_eq!(r[0][1].ref_id, -1);
        assert_eq!(r[0][1].sam_flag, 4);
    }
}

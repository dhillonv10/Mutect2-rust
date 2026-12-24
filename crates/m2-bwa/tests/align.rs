//! BWA-MEM through the vendored sources against alignments obtained from GATK 4.6.1.0's own JNI library
//! (`BwaMemAligner.alignSeqs` on an image GATK's `BwaMemIndexImageCreator` built from the same FASTA).
#![cfg(feature = "vendored-bwa")]

use m2_bwa::{create_index_image_from_fasta, BwaMemAligner, BwaMemIndex, IndexAlgorithm, MEM_F_ALL};
use std::path::Path;

fn data(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name).to_string_lossy().to_string()
}

fn dump(index: &BwaMemIndex, min_seed: i32, drop: f32, split: f32, flag: i32) -> String {
    let mut al = BwaMemAligner::new(index);
    al.set_min_seed_length(min_seed);
    al.set_drop_ratio(drop);
    al.set_split_factor(split);
    al.set_flag(flag);
    let opt = |s: &Option<String>| s.clone().unwrap_or_else(|| "null".to_string());
    let mut out = format!("contigs [{}]\n", index.contig_names().join(", "));
    for (i, line) in std::fs::read_to_string(data("seqs.txt")).unwrap().lines().enumerate() {
        for x in &al.align_seqs(&[line.as_bytes()])[0] {
            out.push_str(&format!(
                "{i}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                x.sam_flag, x.ref_id, x.ref_start, x.ref_end, x.seq_start, x.seq_end, x.map_qual, x.n_mismatches, x.aligner_score,
                x.suboptimal_score, x.cigar, opt(&x.md_tag), opt(&x.xa_tag), x.mate_ref_id, x.mate_ref_start, x.template_len
            ));
        }
    }
    out
}

#[test]
fn alignments_equal_gatks() {
    let fasta = Path::new(env!("CARGO_MANIFEST_DIR")).join("../mutect2-rs/tests/data/faa/mini20.fasta");
    let image = std::env::temp_dir().join(format!("m2-bwa-test-{}.img", std::process::id()));
    create_index_image_from_fasta(&fasta.to_string_lossy(), &image.to_string_lossy(), IndexAlgorithm::Auto).unwrap();
    let index = BwaMemIndex::open(&image.to_string_lossy()).unwrap();
    assert_eq!(index.contig_names(), vec!["20".to_string()]);
    assert_eq!(index.contig_lengths(), vec![300_000]);
    // the options FilterAlignmentArtifacts uses, and bwa's defaults
    let got = dump(&index, 14, 0.2, 0.5, MEM_F_ALL);
    assert!(got == std::fs::read_to_string(data("gatk_alignments_k14_d0.2_r0.5_all.txt")).unwrap(), "alignments differ from GATK's (FilterAlignmentArtifacts options)");
    let got = dump(&index, 19, 0.5, 1.5, 0);
    assert!(got == std::fs::read_to_string(data("gatk_alignments_defaults.txt")).unwrap(), "alignments differ from GATK's (default options)");
    drop(index);
    let _ = std::fs::remove_file(&image);
}

#[test]
fn missing_image_is_an_error() {
    assert!(BwaMemIndex::open("/nonexistent/image.img").is_err());
}

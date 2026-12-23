//! Dumps every alignment of each sequence in a file (one per line) in the format of the Java ground-truth
//! harness: `bwa_dump <image> <seqs.txt> <min-seed-length> <drop-ratio> <split-factor> <flag>`.
use m2_bwa::{BwaMemAligner, BwaMemIndex};
fn opt(s: &Option<String>) -> &str {
    s.as_deref().unwrap_or("null")
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let index = BwaMemIndex::open(&a[1]).unwrap_or_else(|e| panic!("{e}"));
    let mut al = BwaMemAligner::new(&index);
    al.set_min_seed_length(a[3].parse().unwrap());
    al.set_drop_ratio(a[4].parse().unwrap());
    al.set_split_factor(a[5].parse().unwrap());
    al.set_flag(a[6].parse().unwrap());
    let mut out = format!("contigs [{}]\n", index.contig_names().join(", "));
    for (i, line) in std::fs::read_to_string(&a[2]).unwrap().lines().enumerate() {
        for x in &al.align_seqs(&[line.as_bytes()])[0] {
            out.push_str(&format!(
                "{i}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                x.sam_flag, x.ref_id, x.ref_start, x.ref_end, x.seq_start, x.seq_end, x.map_qual, x.n_mismatches, x.aligner_score,
                x.suboptimal_score, x.cigar, opt(&x.md_tag), opt(&x.xa_tag), x.mate_ref_id, x.mate_ref_start, x.template_len
            ));
        }
    }
    print!("{out}");
}

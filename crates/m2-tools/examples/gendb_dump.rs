//! Prints the VCF text GATK reads from a GenomicsDB workspace: `gendb_dump <workspace> <reference.fasta>`.
use std::io::Write;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() != 3 {
        eprintln!("usage: gendb_dump <workspace> <reference.fasta>");
        std::process::exit(2);
    }
    let out = std::io::stdout();
    let mut w = std::io::BufWriter::new(out.lock());
    let r = m2_tools::gendb::for_each_line(std::path::Path::new(&a[1]), Some(std::path::Path::new(&a[2])), &mut |l| Ok(writeln!(w, "{l}")?));
    if let Err(e) = r {
        eprintln!("gendb_dump: {e}");
        std::process::exit(1);
    }
}

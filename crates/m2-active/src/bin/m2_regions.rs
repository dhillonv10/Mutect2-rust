//! Debugging tool: run the Mutect2 assembly-region traversal and dump the regions.
//!
//! m2_regions --reference R.fasta -I tumor.bam [-I normal.bam ...] [--normal SAMPLE ...] [-L 20[:a-b] ...]
//!            --out regions.tsv [--igv out.igv] [--dump-reads reads.txt] [--stats]
//!            [--max-reads-per-alignment-start N]

use m2_active::{cigar_to_string, write_igv_header, write_igv_region, Params, Traversal};
use std::io::{BufWriter, Write};

fn usage() -> ! {
    eprintln!("usage: m2_regions --reference R.fasta -I tumor.bam [-I normal.bam ...] [--normal SAMPLE ...] [-L contig[:a-b] ...] --out regions.tsv [--igv out.igv] [--dump-reads reads.txt] [--max-reads-per-alignment-start N] [--stats]");
    std::process::exit(2)
}

fn phred33(q: &[u8]) -> String { q.iter().map(|&b| (b.min(93) + 33) as char).collect() }

fn main() {
    if let Err(e) = run() { eprintln!("error: {}", e); std::process::exit(1); }
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (mut reference, mut bams, mut normals, mut intervals) = (None, Vec::new(), Vec::new(), Vec::new());
    let (mut out, mut igv, mut dump, mut stats) = (None, None, None, false);
    let mut params = Params::default();
    let mut i = 0;
    while i < args.len() {
        let flag = args[i].clone();
        let mut val = || { i += 1; args.get(i).cloned().unwrap_or_else(|| usage()) };
        match flag.as_str() {
            "--reference" | "-R" => reference = Some(val()),
            "-I" | "--input" => bams.push(val()),
            "--normal" | "-normal" | "--normal-sample" => normals.push(val()),
            "-L" | "--intervals" => intervals.push(val()),
            "--out" | "-O" => out = Some(val()),
            "--igv" => igv = Some(val()),
            "--dump-reads" => dump = Some(val()),
            "--max-reads-per-alignment-start" => params.max_reads_per_alignment_start = val().parse()?,
            "--stats" => stats = true,
            _ => usage(),
        }
        i += 1;
    }
    let (Some(reference), Some(out)) = (reference, out) else { usage() };
    if bams.is_empty() { usage(); }
    let t0 = std::time::Instant::now();
    // intervals need the dictionary: open once with no intervals to get the header, then build the real traversal
    let probe = Traversal::new(&bams, &reference, &[], &normals, params.clone())?;
    let locs = intervals.iter().map(|s| probe.header().parse_interval(s)).collect::<Result<Vec<_>, _>>()?;
    drop(probe);
    let mut trav = Traversal::new(&bams, &reference, &locs, &normals, params)?;
    let names = trav.header().seq_dict.names.clone();
    let mut out = BufWriter::new(std::fs::File::create(out)?);
    let mut igv = match igv { Some(p) => { let mut w = BufWriter::new(std::fs::File::create(p)?); write_igv_header(&mut w)?; Some(w) } None => None };
    let mut dump = match dump { Some(p) => Some(BufWriter::new(std::fs::File::create(p)?)), None => None };
    let (mut n_reads, mut max_live) = (0usize, 0usize);
    while let Some(region) = trav.next() {
        let region = region?;
        let contig = &names[region.loc.tid as usize];
        writeln!(out, "{}\t{}\t{}\t{}\t{}", contig, region.loc.start, region.loc.end, if region.is_active { 1 } else { 0 }, region.reads.len())?;
        if let Some(w) = igv.as_mut() { write_igv_region(w, contig, &region.loc, region.is_active)?; }
        if let Some(w) = dump.as_mut() {
            writeln!(w, "R\t{}\t{}\t{}\t{}\t{}", contig, region.loc.start, region.loc.end, region.is_active, region.reads.len())?;
            for r in &region.reads {
                writeln!(w, "{}\t{}\t{}\t{}\t{}\t{}\t{}", r.name, r.flags, r.start, cigar_to_string(&r.cigar), phred33(&r.quals),
                         r.base_ins_quals.as_deref().map(phred33).unwrap_or_else(|| "*".into()), r.base_del_quals.as_deref().map(phred33).unwrap_or_else(|| "*".into()))?;
            }
        }
        n_reads += region.reads.len();
        max_live = max_live.max(trav.live_reads());
    }
    out.flush()?;
    if let Some(w) = igv.as_mut() { w.flush()?; }
    if let Some(w) = dump.as_mut() { w.flush()?; }
    let st = trav.stats();
    eprintln!("samples (canonical order): {:?}; normal flags {:?}", trav.header().samples, trav.is_normal());
    eprintln!("{} regions ({} active), {} region-reads, callable={}, downsampled={}, max live reads={}, {:.2}s",
              st.regions, st.active_regions, n_reads, st.callable_sites, st.reads_downsampled, max_live, t0.elapsed().as_secs_f64());
    if stats { eprintln!("{}", st.filter_counts.summary()); }
    Ok(())
}

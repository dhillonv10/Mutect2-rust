//! Debugging tool: run the Mutect2 assembly-region traversal and dump the regions.
//!
//! m2_regions --reference R.fasta -I tumor.bam [-I normal.bam ...] [--normal SAMPLE ...] [-L 20[:a-b] ...]
//!            --out regions.tsv [--igv out.igv] [--dump-reads reads.txt] [--stats]
//!            [--max-reads-per-alignment-start N] [--threads N] [--inactive-reads] [--compare-serial]
//!            [--force-active] [--alleles sites.vcf [--force-call-filtered-alleles]] [--f1r2-tar-gz out.tar.gz [--f1r2-median-mq N] [--f1r2-min-bq N] [--f1r2-max-depth N]]
//!
//! `--threads 1` selects the single-threaded reference traversal (default: all cores). `--inactive-reads` also
//! attaches / dumps the reads of inactive regions. `--compare-serial` additionally runs the single-threaded
//! traversal and fails unless both modes yield exactly the same regions, reads and statistics.

use m2_active::{cigar_to_string, write_igv_header, write_igv_region, Params, Traversal};
use std::io::{BufWriter, Write};

fn usage() -> ! {
    eprintln!("usage: m2_regions --reference R.fasta -I tumor.bam [-I normal.bam ...] [--normal SAMPLE ...] [-L contig[:a-b] ...] --out regions.tsv [--igv out.igv] [--dump-reads reads.txt] [--max-reads-per-alignment-start N] [--stats]");
    std::process::exit(2)
}

/// field-by-field equality of two regions (including read ids and qualities)
fn same_region(a: &m2_active::AssemblyRegion, b: &m2_active::AssemblyRegion) -> bool {
    a.loc == b.loc && a.padded_loc == b.padded_loc && a.is_active == b.is_active && a.reads.len() == b.reads.len()
        && a.reads.iter().zip(&b.reads).all(|(x, y)| x.id == y.id && x.name == y.name && x.flags == y.flags && x.tid == y.tid && x.start == y.start && x.mapq == y.mapq
            && x.cigar == y.cigar && x.bases == y.bases && x.quals == y.quals && x.mate_tid == y.mate_tid && x.mate_start == y.mate_start && x.tlen == y.tlen
            && x.sample == y.sample && x.read_group == y.read_group && x.base_ins_quals == y.base_ins_quals && x.base_del_quals == y.base_del_quals)
}

fn phred33(q: &[u8]) -> String { q.iter().map(|&b| (b.min(93) + 33) as char).collect() }

fn main() {
    if let Err(e) = run() { eprintln!("error: {}", e); std::process::exit(1); }
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (mut reference, mut bams, mut normals, mut intervals) = (None, Vec::new(), Vec::new(), Vec::new());
    let (mut out, mut igv, mut dump, mut stats, mut compare) = (None, None, None, false, false);
    let mut f1r2_out: Option<String> = None;
    let (mut alleles, mut force_call_filtered): (Option<String>, bool) = (None, false);
    let mut f1r2 = m2_active::F1r2Params::default();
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
            "--threads" => params.threads = val().parse()?,
            "--inactive-reads" => params.inactive_region_reads = true,
            "--compare-serial" => compare = true,
            "--force-active" => params.force_active = true,
            "--alleles" => alleles = Some(val()),
            "--force-call-filtered-alleles" => force_call_filtered = true,
            "--f1r2-tar-gz" => f1r2_out = Some(val()),
            "--f1r2-median-mq" => f1r2.min_median_map_qual = val().parse()?,
            "--f1r2-min-bq" => f1r2.min_base_quality = val().parse()?,
            "--f1r2-max-depth" => f1r2.max_depth = val().parse()?,
            _ => usage(),
        }
        i += 1;
    }
    let (Some(reference), Some(out)) = (reference, out) else { usage() };
    if bams.is_empty() { usage(); }
    if f1r2_out.is_some() { params.f1r2 = Some(f1r2); }
    let t0 = std::time::Instant::now();
    // intervals need the dictionary: open once with no intervals to get the header, then build the real traversal
    let probe = Traversal::new(&bams, &reference, &[], &normals, params.clone())?;
    let locs = intervals.iter().map(|s| probe.header().parse_interval(s)).collect::<Result<Vec<_>, _>>()?;
    drop(probe);
    let mut trav = Traversal::new(&bams, &reference, &locs, &normals, params.clone())?;
    // the reference run for --compare-serial, advanced in lock-step
    let mut serial = if compare { Some(Traversal::new(&bams, &reference, &locs, &normals, Params { threads: 1, ..params.clone() })?) } else { None };
    if let Some(p) = &alleles {
        // the isActive side of force-calling only: loci covered by the given alleles are active
        let sites = m2_active::ForcedSites::from_vcf(p, &trav.header().seq_dict, force_call_filtered)?;
        if let Some(s) = serial.as_mut() { s.set_locus_resources(Some(Box::new(sites.clone()))); }
        trav.set_locus_resources(Some(Box::new(sites)));
    }
    let names = trav.header().seq_dict.names.clone();
    let mut out = BufWriter::new(std::fs::File::create(out)?);
    let mut igv = match igv { Some(p) => { let mut w = BufWriter::new(std::fs::File::create(p)?); write_igv_header(&mut w)?; Some(w) } None => None };
    let mut dump = match dump { Some(p) => Some(BufWriter::new(std::fs::File::create(p)?)), None => None };
    let (mut n_reads, mut max_live) = (0usize, 0usize);
    while let Some(region) = trav.next() {
        let region = region?;
        if let Some(s) = serial.as_mut() {
            let expected = s.next().ok_or("--compare-serial: the single-threaded traversal yields fewer regions")??;
            if !same_region(&expected, &region) {
                return Err(format!("--compare-serial: region mismatch: serial {} active={} reads={} / parallel {} active={} reads={}",
                                   expected.loc, expected.is_active, expected.reads.len(), region.loc, region.is_active, region.reads.len()).into());
            }
        }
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
    if let Some(p) = &f1r2_out {
        trav.write_f1r2(p)?;
        // with --compare-serial the single-threaded counts go to <out>.serial.tar.gz (compare the members)
        if let Some(s) = serial.as_mut() { while s.next().transpose()?.is_some() {} s.write_f1r2(format!("{}.serial.tar.gz", p))?; }
    }
    if let Some(s) = serial.as_mut() {
        if s.next().is_some() { return Err("--compare-serial: the single-threaded traversal yields more regions".into()); }
        let e = s.stats();
        if e.callable_sites != st.callable_sites || e.filter_counts.summary() != st.filter_counts.summary() || e.reads_downsampled != st.reads_downsampled
            || e.regions != st.regions || e.active_regions != st.active_regions {
            return Err(format!("--compare-serial: statistics differ: serial {:?} / parallel {:?}", e, st).into());
        }
        eprintln!("--compare-serial: identical ({} regions, {} active, {} region-reads, callable {})", st.regions, st.active_regions, n_reads, st.callable_sites);
    }
    if let Some((chunks, exact, stream)) = trav.parallel_chunk_counts() {
        eprintln!("parallel mode: {} chunks ({} re-run with the serial engine, {} streamed)", chunks + stream, exact, stream);
    } else {
        eprintln!("single-threaded mode");
    }
    eprintln!("samples (canonical order): {:?}; normal flags {:?}", trav.header().samples, trav.is_normal());
    eprintln!("{} regions ({} active), {} region-reads, callable={}, downsampled={}, max live reads={}, {:.2}s",
              st.regions, st.active_regions, n_reads, st.callable_sites, st.reads_downsampled, max_live, t0.elapsed().as_secs_f64());
    if stats { eprintln!("{}", st.filter_counts.summary()); }
    Ok(())
}

//! Debugging tool: run local assembly + trimming over active regions and dump the result in the line format of
//! the Java differential dumper (see NOTES.md, "Verification").
//!
//! Regions come either from the Rust traversal (crate `m2-active`, feature `traversal`):
//!   m2_assemble --reference R.fasta -I tumor.bam [-I normal.bam] [--normal SAMPLE] [-L 20[:a-b]] --out dump.txt
//! or from a region/read dump written by the Java dumper (`--dump-input`):
//!   m2_assemble --reference R.fasta --from-dump java.input.txt --out dump.txt
//!
//! Options: --verbose-reads (one line per read at each stage), --repeat N (assemble each region N times, for
//! profiling), --quiet (no dump, timing only), and the GATK assembly arguments --kmer-size,
//! --dont-increase-kmer-sizes-for-cycles, --allow-non-unique-kmers-in-ref, --max-num-haplotypes-in-population,
//! --min-dangling-branch-length, --num-matching-bases-in-dangling-end-to-recover,
//! --adaptive-pruning-initial-error-rate, --pruning-lod-threshold, --pruning-seeding-lod-threshold,
//! --max-unpruned-variants, --max-mnp-distance, --padding-around-snps/-indels/-strs.
//!
//! Per active region:
//!   REGION contig start end paddedStart paddedEnd
//!   INPUT n digest          reads after cleanOverlappingReadPairs
//!   DEDUP n digest          after removeUnmarkedDuplicates
//!   FINALIZED n digest      after finalizeRegion
//!   PADREF start end        padded reference loc
//!   UH isRef alignStart locStart-locEnd cigar scoreBits kmerSize bases     (untrimmed haplotypes, in order)
//!   EV start ref alt        variation events
//!   RESULT OK | NOCALL_EMPTY | NOCALL_TRIM | NOCALL_NOVAR
//!   GSPAN start end paddedStart paddedEnd
//!   H ...                   trimmed haplotypes (as UH)
//!   GREADS n digest         reads of the region for genotyping

use m2_assembly::dump::{parse_dump_read, Dumper};
use m2_assembly::{assemble_and_trim_with, AssemblyParams, AssemblyWorkspace, RegionInput};
use m2_core::reference::Reference;
use m2_core::types::Loc;
use std::io::{BufRead, BufWriter, Write};

fn usage() -> ! {
    eprintln!("usage: m2_assemble --reference R.fasta (--from-dump java.input.txt | -I tumor.bam [-I normal.bam ...] [--normal SAMPLE ...] [-L contig[:a-b] ...]) --out dump.txt [--verbose-reads] [--repeat N] [--quiet]");
    std::process::exit(2)
}

struct Runner<'a> { params: AssemblyParams, ws: AssemblyWorkspace, out: Option<BufWriter<std::fs::File>>, verbose: bool, repeat: usize,
                    reference: &'a mut Reference, n_regions: usize, n_ok: usize, n_haps: usize, assembly_time: std::time::Duration }
impl Runner<'_> {
    fn run(&mut self, contig_name: &str, region: RegionInput) -> std::io::Result<()> {
        let contig = self.reference.contig(region.loc.tid)?;
        let contig_len = contig.len() as i64;
        let mut d = Dumper::new(self.verbose);
        d.region(contig_name, &region);
        let t0 = std::time::Instant::now();
        for _ in 1..self.repeat { let _ = m2_assembly::assemble_and_trim(region.clone(), &contig, contig_len, &self.params); }
        let result = assemble_and_trim_with(region, &contig, contig_len, &self.params, &mut self.ws, &mut d);
        self.assembly_time += t0.elapsed();
        self.n_regions += 1;
        if let Ok(r) = &result { self.n_ok += 1; self.n_haps += r.haplotypes.len(); }
        d.result(&result);
        if let Some(w) = self.out.as_mut() { w.write_all(d.out.as_bytes())?; }
        Ok(())
    }
}

fn from_dump(path: &str, runner: &mut Runner) -> Result<(), Box<dyn std::error::Error>> {
    let f = std::io::BufReader::with_capacity(1 << 20, std::fs::File::open(path)?);
    let mut lines = f.lines();
    let mut samples: Vec<String> = Vec::new();
    let mut id = 0u64;
    while let Some(line) = lines.next() {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        if f[0] != "REGION" { return Err(format!("expected REGION line, got {line}").into()); }
        let tid = runner.reference.dict().tid(f[1]).ok_or("unknown contig")?;
        let n: usize = f[6].parse()?;
        let mut reads = Vec::with_capacity(n);
        for _ in 0..n {
            let l = lines.next().ok_or("truncated dump")??;
            id += 1;
            reads.push(parse_dump_read(&l, &mut samples, id)?);
        }
        let region = RegionInput { loc: Loc::new(tid, f[2].parse()?, f[3].parse()?), padded_loc: Loc::new(tid, f[4].parse()?, f[5].parse()?), reads, sample_count: 2 };
        runner.run(f[1], region)?;
    }
    Ok(())
}

#[cfg(feature = "traversal")]
fn from_traversal(bams: &[String], reference: &str, normals: &[String], intervals: &[String], runner: &mut Runner) -> Result<(), Box<dyn std::error::Error>> {
    use m2_active::{Params, Traversal};
    let probe = Traversal::new(bams, reference, &[], normals, Params::default())?;
    let locs = intervals.iter().map(|s| probe.header().parse_interval(s)).collect::<Result<Vec<_>, _>>()?;
    drop(probe);
    let mut trav = Traversal::new(bams, reference, &locs, normals, Params::default())?;
    let names = trav.header().seq_dict.names.clone();
    let sample_count = trav.header().samples.len();
    while let Some(region) = trav.next() {
        let region = region?;
        if !region.is_active { continue; }
        let name = names[region.loc.tid as usize].clone();
        runner.run(&name, RegionInput { loc: region.loc, padded_loc: region.padded_loc, reads: region.reads, sample_count })?;
    }
    Ok(())
}
#[cfg(not(feature = "traversal"))]
fn from_traversal(_: &[String], _: &str, _: &[String], _: &[String], _: &mut Runner) -> Result<(), Box<dyn std::error::Error>> {
    Err("built without the `traversal` feature; use --from-dump".into())
}

fn main() {
    if let Err(e) = run() { eprintln!("error: {e}"); std::process::exit(1); }
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (mut reference, mut bams, mut normals, mut intervals) = (None, Vec::new(), Vec::new(), Vec::new());
    let (mut out, mut dump, mut verbose, mut repeat, mut quiet) = (None, None, false, 1usize, false);
    let mut params = AssemblyParams::default();
    let mut kmers_set = false;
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
            "--from-dump" => dump = Some(val()),
            "--verbose-reads" => verbose = true,
            "--repeat" => repeat = val().parse()?,
            "--quiet" => quiet = true,
            // assembly arguments, named as in GATK
            "--kmer-size" => { if !kmers_set { params.kmer_sizes.clear(); kmers_set = true; } params.kmer_sizes.push(val().parse()?) }
            "--dont-increase-kmer-sizes-for-cycles" => params.dont_increase_kmer_sizes_for_cycles = true,
            "--allow-non-unique-kmers-in-ref" => params.allow_non_unique_kmers_in_ref = true,
            "--max-num-haplotypes-in-population" => params.max_num_haplotypes_in_population = val().parse()?,
            "--min-dangling-branch-length" => params.min_dangling_branch_length = val().parse()?,
            "--num-matching-bases-in-dangling-end-to-recover" => params.min_matching_bases_to_dangling_end_recovery = val().parse()?,
            "--adaptive-pruning-initial-error-rate" => params.initial_error_rate_for_pruning = val().parse()?,
            "--pruning-lod-threshold" => params.pruning_log_odds_threshold = val().parse()?,
            "--pruning-seeding-lod-threshold" => params.pruning_seeding_log_odds_threshold = val().parse()?,
            "--max-unpruned-variants" => params.max_unpruned_variants = val().parse()?,
            "--max-mnp-distance" => params.max_mnp_distance = val().parse()?,
            "--padding-around-snps" => params.snp_padding_for_genotyping = val().parse()?,
            "--padding-around-indels" => params.indel_padding_for_genotyping = val().parse()?,
            "--padding-around-strs" => params.str_padding_for_genotyping = val().parse()?,
            _ => usage(),
        }
        i += 1;
    }
    let Some(reference_path) = reference else { usage() };
    if !quiet && out.is_none() { usage(); }
    let t0 = std::time::Instant::now();
    let mut reference = Reference::open(&reference_path)?;
    let out = match (&out, quiet) { (Some(p), false) => Some(BufWriter::with_capacity(1 << 20, std::fs::File::create(p)?)), _ => None };
    let mut runner = Runner { params, ws: AssemblyWorkspace::new(), out, verbose, repeat, reference: &mut reference,
                              n_regions: 0, n_ok: 0, n_haps: 0, assembly_time: Default::default() };
    match dump {
        Some(p) => from_dump(&p, &mut runner)?,
        None => { if bams.is_empty() { usage(); } from_traversal(&bams, &reference_path, &normals, &intervals, &mut runner)? }
    }
    if let Some(w) = runner.out.as_mut() { w.flush()?; }
    eprintln!("{} active regions, {} with haplotypes for genotyping ({} haplotypes), assembly+trim {:.3}s, total {:.2}s",
              runner.n_regions, runner.n_ok, runner.n_haps, runner.assembly_time.as_secs_f64(), t0.elapsed().as_secs_f64());
    Ok(())
}

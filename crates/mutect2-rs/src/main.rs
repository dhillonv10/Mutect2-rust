//! mutect2-rs: a Rust port of GATK Mutect2 (4.6.1.0 default short-read path).
//!
//! Pipeline: traversal + active-region detection (single thread, in genomic order) ->
//! per-region [assembly -> PairHMM likelihoods -> somatic genotyping] on a worker pool ->
//! ordered VCF output + `.stats`.

use m2_active::{Params as ActiveParams, Traversal};
use m2_assembly::{assemble_and_trim_with, AssemblyParams, AssemblyWorkspace, NoObserver, RegionInput};
use m2_active::reference::Reference;
use m2_core::Loc;
use m2_genotype::resources::ActiveRegionResources;
use m2_genotype::{call_mutations, write_stats, GenotypingContext, GenotypingParams, VariantRecord, VcfSites, VcfWriter};
use m2_likelihood::{compute_read_likelihoods_with, LikelihoodParams, LikelihoodScratch, PairHmmImpl};
use std::io::{BufRead, BufWriter};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc::{channel, sync_channel};
use std::sync::{Arc, Mutex};
use std::time::Instant;

mod filter_cmd;

type Res<T> = Result<T, Box<dyn std::error::Error>>;

// [gvcf/bamout] reference-confidence output (-ERC) and --bam-output live in their own module
mod ext;

const USAGE: &str = "mutect2-rs - Rust port of GATK Mutect2\n\n\
usage: mutect2-rs -R ref.fasta -I tumor.bam [-I normal.bam ...] [-normal SAMPLE ...] -O out.vcf [options]\n\n\
  -R, --reference FILE            indexed FASTA (.fai)\n\
  -I, --input FILE                coordinate-sorted, indexed BAM (repeatable)\n\
  -normal, --normal-sample NAME   SM name of a matched normal (repeatable)\n\
  -L, --intervals STR|FILE        contig, contig:start-end, or a .list/.intervals/.interval_list/.bed file (repeatable)\n\
  -O, --output FILE               output VCF (a FILE.stats is written next to it)\n\
  --germline-resource FILE        population VCF with AF (plain or gz)\n\
  -pon, --panel-of-normals FILE   panel of normals VCF\n\
  --threads N                     worker threads (default: all cores)\n\
  --pair-hmm-implementation X     FASTEST_AVAILABLE (default; bit-identical to GATK's native kernel) | LOGLESS_CACHING\n\
  --f1r2-tar-gz FILE              collect F1R2 counts for LearnReadOrientationModel (FILE must end in .tar.gz);\n\
                                  with --f1r2-median-mq N (50), --f1r2-min-bq N (20), --f1r2-max-depth N (200)\n\
  --force-active                  treat every region as active\n\
  --genotype-germline-sites / --genotype-pon-sites   keep germline-resource / panel-of-normals sites active\n\
  --timing-json FILE              write run statistics (stage timings, region counts) as JSON\n\
  --quiet                         no progress / summary on stderr\n";

struct Args {
    reference: String,
    bams: Vec<String>,
    normals: Vec<String>,
    intervals: Vec<String>,
    output: String,
    germline: Option<String>,
    pon: Option<String>,
    threads: usize,
    pair_hmm: PairHmmImpl,
    quiet: bool,
    timing_json: Option<String>,
    // [gvcf/bamout]
    ext: ext::ExtArgs,
    f1r2_tar_gz: Option<String>,
    active: ActiveParams,
}

fn parse_args() -> Res<Args> {
    let mut a = Args { reference: String::new(), bams: vec![], normals: vec![], intervals: vec![], output: String::new(), germline: None, pon: None,
        threads: std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1), pair_hmm: LikelihoodParams::default().pair_hmm, quiet: false, timing_json: None, ext: ext::ExtArgs::default(),
        f1r2_tar_gz: None, active: ActiveParams::default() };
    let mut f1r2 = m2_active::F1r2Params::default();
    // [gvcf/bamout] the options of `ext` are taken out of the argument list first
    let (ext_args, rest) = ext::extract_args(std::env::args().skip(if std::env::args().nth(1).as_deref() == Some("Mutect2") { 2 } else { 1 }).collect())?;
    a.ext = ext_args;
    let mut it = rest.into_iter();
    while let Some(k) = it.next() {
        let mut val = || it.next().ok_or_else(|| format!("missing value for {k}"));
        match k.as_str() {
            "-R" | "--reference" => a.reference = val()?,
            "-I" | "--input" => a.bams.push(val()?),
            "-normal" | "--normal" | "--normal-sample" => a.normals.push(val()?),
            "-L" | "--intervals" => a.intervals.push(val()?),
            "-O" | "--output" => a.output = val()?,
            "--germline-resource" => a.germline = Some(val()?),
            "-pon" | "--panel-of-normals" => a.pon = Some(val()?),
            "--threads" => a.threads = val()?.parse::<usize>()?.max(1),
            "--pair-hmm-implementation" => {
                a.pair_hmm = match val()?.as_str() {
                    "LOGLESS_CACHING" | "EXACT" => PairHmmImpl::JavaExact,
                    "FASTEST_AVAILABLE" | "AVX_LOGLESS_CACHING" | "AVX_LOGLESS_CACHING_OMP" => LikelihoodParams::default().pair_hmm,
                    o => return Err(format!("unsupported pair HMM implementation {o}").into()),
                }
            }
            "--quiet" => a.quiet = true,
            "--timing-json" => a.timing_json = Some(val()?),
            "--f1r2-tar-gz" => a.f1r2_tar_gz = Some(val()?),
            "--f1r2-median-mq" => f1r2.min_median_map_qual = val()?.parse()?,
            "--f1r2-min-bq" => f1r2.min_base_quality = val()?.parse()?,
            "--f1r2-max-depth" => f1r2.max_depth = val()?.parse()?,
            "--force-active" => a.active.force_active = true,
            "--genotype-germline-sites" => a.active.genotype_germline_sites = true,
            "--genotype-pon-sites" => a.active.genotype_pon_sites = true,
            "-h" | "--help" => { print!("{USAGE}{}", ext::USAGE); std::process::exit(0) }
            o => return Err(format!("unknown argument {o}\n\n{USAGE}").into()),
        }
    }
    if a.reference.is_empty() || a.bams.is_empty() || a.output.is_empty() { return Err(format!("-R, -I and -O are required\n\n{USAGE}").into()); }
    if let Some(p) = &a.f1r2_tar_gz {
        // Mutect2.onTraversalStart
        if !p.ends_with(".tar.gz") { return Err(format!("--f1r2-tar-gz file must end in .tar.gz: {p}").into()); }
        a.active.f1r2 = Some(f1r2);
    }
    Ok(a)
}

/// Expand `-L` arguments: literal intervals or interval files.
fn expand_intervals(specs: &[String]) -> Res<Vec<String>> {
    let mut out = Vec::new();
    for s in specs {
        let is_file = [".list", ".intervals", ".interval_list", ".bed"].iter().any(|e| s.ends_with(e)) && std::path::Path::new(s).is_file();
        if !is_file { out.push(s.clone()); continue; }
        let bed = s.ends_with(".bed");
        for line in std::io::BufReader::new(std::fs::File::open(s)?).lines() {
            let line = line?;
            let t = line.trim();
            if t.is_empty() || t.starts_with('@') || t.starts_with('#') || t.starts_with("track") || t.starts_with("browser") { continue; }
            let f: Vec<&str> = t.split('\t').collect();
            if bed { if f.len() < 3 { return Err(format!("bad BED line: {t}").into()); } out.push(format!("{}:{}-{}", f[0], f[1].parse::<i64>()? + 1, f[2])); }
            else if f.len() >= 3 && f[1].parse::<i64>().is_ok() { out.push(format!("{}:{}-{}", f[0], f[1], f[2])); }
            else { out.push(t.to_string()); }
        }
    }
    Ok(out)
}

struct Job { seq: u64, region: m2_active::AssemblyRegion, contig: Arc<Vec<u8>>, contig_len: i64 }

fn main() {
    if let Err(e) = run() { eprintln!("mutect2-rs: error: {e}"); std::process::exit(1); }
}

fn run() -> Res<()> {
    if let Some(r) = filter_cmd::dispatch() { return r; }
    let args = parse_args()?;
    let t0 = Instant::now();
    // [gvcf/bamout] reference-confidence mode and --bam-output run their own (streaming) pipeline
    if args.ext.enabled() { return ext::run(&args, t0); }
    let log = |m: &str| if !args.quiet { eprintln!("[{:8.2}s] {m}", t0.elapsed().as_secs_f64()) };

    // the header is needed to resolve intervals; open once without intervals, then for real
    let probe = Traversal::new(&args.bams, &args.reference, &[], &args.normals, ActiveParams::default())?;
    for n in &args.normals {
        if !probe.header().samples.contains(n) { return Err(format!("normal sample '{n}' is not in the BAM headers (samples: {:?})", probe.header().samples).into()); }
    }
    let locs: Vec<Loc> = expand_intervals(&args.intervals)?.iter().map(|s| probe.header().parse_interval(s)).collect::<Result<_, _>>()?;
    drop(probe);
    let mut traversal = Traversal::new(&args.bams, &args.reference, &locs, &args.normals, ActiveParams { threads: args.threads, ..args.active.clone() })?;
    let header = traversal.header().clone();

    let mut ctx = GenotypingContext::from_header(&header, &args.normals, GenotypingParams { min_af: args.ext.min_af, genotype_germline_sites: args.active.genotype_germline_sites, ..GenotypingParams::default() });
    let mut active_res = ActiveRegionResources::default();
    if let Some(p) = &args.germline {
        let g = Arc::new(VcfSites::open(p, &header.seq_dict)?);
        log(&format!("germline resource: {} records", g.len()));
        active_res.germline_resource = Some(g.clone());
        ctx = ctx.with_germline_resource(g);
    }
    if let Some(p) = &args.pon {
        let g = Arc::new(VcfSites::open(p, &header.seq_dict)?);
        log(&format!("panel of normals: {} records", g.len()));
        active_res.panel_of_normals = Some(g.clone());
        ctx = ctx.with_panel_of_normals(g);
    }
    if args.germline.is_some() || args.pon.is_some() { traversal.set_locus_resources(Some(Box::new(active_res))); }
    let ctx = Arc::new(ctx);
    let n_samples = header.samples.len();
    let assembly_params = Arc::new(AssemblyParams::default());
    let lik_params = Arc::new(LikelihoodParams { pair_hmm: args.pair_hmm, ..LikelihoodParams::default() });

    // worker pool
    let (job_tx, job_rx) = sync_channel::<Job>(args.threads * 8);
    let job_rx = Arc::new(Mutex::new(job_rx));
    let (res_tx, res_rx) = channel::<(u64, Result<Vec<VariantRecord>, String>)>();
    let stage_ns: Arc<[AtomicU64; 3]> = Arc::new([AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0)]);
    let mut workers = Vec::new();
    for _ in 0..args.threads {
        let (job_rx, res_tx, ctx, ap, lp, stage_ns) = (job_rx.clone(), res_tx.clone(), ctx.clone(), assembly_params.clone(), lik_params.clone(), stage_ns.clone());
        workers.push(std::thread::Builder::new().stack_size(64 << 20).spawn(move || {
            let mut ws = AssemblyWorkspace::new();
            let mut scratch = LikelihoodScratch::new();
            loop {
                let job = { let g = job_rx.lock().unwrap(); g.recv() };
                let Ok(job) = job else { break };
                let seq = job.seq;
                let loc = job.region.loc;
                let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| call_region(job, n_samples, &ctx, &ap, &lp, &mut ws, &mut scratch, &stage_ns)));
                let r = r.map_err(|e| {
                    let msg = e.downcast_ref::<String>().cloned().or_else(|| e.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_default();
                    format!("internal error in region {}:{}-{}: {msg}", ctx.seq_dict.name(loc.tid), loc.start, loc.end)
                });
                if res_tx.send((seq, r)).is_err() { break; }
            }
        })?);
    }
    drop(res_tx);

    // traversal on this thread
    let mut reference = Reference::open(&args.reference)?;
    let mut cur: Option<(i32, Arc<Vec<u8>>)> = None;
    let mut seq = 0u64;
    let mut last_log = Instant::now();
    for region in &mut traversal {
        let region = region?;
        if !region.is_active || region.reads.is_empty() { continue; }
        let tid = region.loc.tid;
        if cur.as_ref().map(|c| c.0) != Some(tid) {
            let name = header.seq_dict.name(tid);
            let rtid = reference.dict().tid(name).ok_or_else(|| format!("contig {name} is not in the reference"))?;
            if reference.dict().len(rtid) != header.seq_dict.len(tid) { return Err(format!("contig {name} has different lengths in the BAM header and the reference").into()); }
            cur = Some((tid, reference.contig(rtid)?));
        }
        if !args.quiet && last_log.elapsed().as_secs() >= 10 {
            log(&format!("at {}:{}  ({} active regions)", header.seq_dict.name(tid), region.loc.start, seq));
            last_log = Instant::now();
        }
        let contig = cur.as_ref().unwrap().1.clone();
        job_tx.send(Job { seq, contig_len: header.seq_dict.len(tid), region, contig }).map_err(|_| "worker pool died")?;
        seq += 1;
    }
    drop(job_tx);
    let stats = traversal.stats();
    let t_trav = t0.elapsed().as_secs_f64();

    let mut results: Vec<(u64, Vec<VariantRecord>)> = Vec::with_capacity(seq as usize);
    for (s, r) in res_rx { results.push((s, r?)); }
    for w in workers { w.join().map_err(|_| "worker thread panicked")?; }
    if results.len() as u64 != seq { return Err("lost region results".into()); }
    results.sort_by_key(|r| r.0);

    let cmdline = format!("##Mutect2RsCommandLine=<ID=mutect2-rs,Version=\"{}\",CommandLine=\"{}\">", env!("CARGO_PKG_VERSION"), std::env::args().collect::<Vec<_>>().join(" ").replace('"', "'"));
    let mut w = VcfWriter::new(BufWriter::new(std::fs::File::create(&args.output)?), &ctx, None, &[cmdline])?;
    let mut n = 0usize;
    for (_, recs) in &results { n += recs.len(); w.write_records(recs.iter())?; }
    w.finish()?;
    write_stats(format!("{}.stats", args.output), stats.callable_sites)?;
    if let Some(p) = &args.f1r2_tar_gz { traversal.write_f1r2(p)?; }

    if let Some(p) = &args.timing_json {
        let s = |i: usize| stage_ns[i].load(Ordering::Relaxed) as f64 / 1e9;
        std::fs::write(p, format!("{{\"threads\": {}, \"regions\": {}, \"active_regions\": {}, \"records\": {}, \"callable_sites\": {}, \"reads_processed\": {}, \"traversal_wall_s\": {:.3}, \"total_wall_s\": {:.3}, \"assembly_cpu_s\": {:.3}, \"likelihood_cpu_s\": {:.3}, \"genotyping_cpu_s\": {:.3}}}\n",
            args.threads, stats.regions, stats.active_regions, n, stats.callable_sites, stats.filter_counts.processed, t_trav, t0.elapsed().as_secs_f64(), s(0), s(1), s(2)))?;
    }
    if !args.quiet {
        eprint!("{}", stats.filter_counts.summary());
        let s = |i: usize| stage_ns[i].load(Ordering::Relaxed) as f64 / 1e9;
        log(&format!("done: {} regions ({} active), {} records, callable sites {}; traversal wall {:.2}s; worker cpu: assembly {:.2}s, likelihoods {:.2}s, genotyping {:.2}s; threads {}",
            stats.regions, stats.active_regions, n, stats.callable_sites, t_trav, s(0), s(1), s(2), args.threads));
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn call_region(job: Job, n_samples: usize, ctx: &GenotypingContext, ap: &AssemblyParams, lp: &LikelihoodParams, ws: &mut AssemblyWorkspace,
               scratch: &mut LikelihoodScratch, stage_ns: &[AtomicU64; 3]) -> Vec<VariantRecord> {
    let Job { region, contig, contig_len, .. } = job;
    let t = Instant::now();
    let original_padded = region.padded_loc;
    let input = RegionInput { loc: region.loc, padded_loc: region.padded_loc, reads: region.reads, sample_count: n_samples };
    let asm = assemble_and_trim_with(input, &contig, contig_len, ap, ws, &mut NoObserver);
    stage_ns[0].fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
    let Ok(asm) = asm else { return Vec::new() };
    let t = Instant::now();
    let lik = compute_read_likelihoods_with(scratch, &asm.haplotypes, asm.ref_haplotype, asm.padded_reference_loc, asm.reads, n_samples, lp);
    stage_ns[1].fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
    let t = Instant::now();
    let calls = call_mutations(lik, asm.padded_reference_loc, &asm.full_reference_with_padding, asm.genotyping_span, original_padded, &contig, ctx);
    stage_ns[2].fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
    calls
}

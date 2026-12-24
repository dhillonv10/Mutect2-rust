//! mutect2-rs: a Rust port of GATK Mutect2 (4.6.1.0 default short-read path).
//!
//! Pipeline: traversal + active-region detection (single thread, in genomic order) ->
//! per-region [assembly -> PairHMM likelihoods -> somatic genotyping] on a worker pool ->
//! ordered VCF output + `.stats`.

use m2_active::{Params as ActiveParams, Traversal};
use m2_assembly::{assemble_and_trim_given, AssemblyParams, AssemblyWorkspace, NoObserver, RegionInput};
use m2_active::reference::Reference; // reads plain and bgzip-compressed FASTA
use m2_core::Loc;
use m2_genotype::resources::ActiveRegionResources;
use m2_genotype::{call_mutations_given, write_stats, GenotypingContext, VariantRecord, VcfSites, VcfWriter};
use m2_likelihood::{compute_read_likelihoods_with, LikelihoodParams, LikelihoodScratch};
use std::io::{BufWriter, Write};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc::{channel, sync_channel};
use std::sync::{Arc, Mutex};
use std::time::Instant;

mod argv;
mod cli;
mod intervals;
mod side;
mod flow_cmd;
mod m3_cmd;
mod filter_cmd;
mod faa_cmd;
// companion tools (GetPileupSummaries, CalculateContamination, ...)
mod tool_args;
mod tools_cmd;
mod wdl_cmd;
// [tools] bgzip/tabix/md5/sites-only output plumbing
mod out_cmd;
// [gvcf/bamout] reference-confidence output (-ERC) and --bam-output live in their own module
mod ext;

type Res<T> = Result<T, Box<dyn std::error::Error>>;

/// `--alleles`: the force-calling records.
pub(crate) struct Given { sites: Arc<VcfSites>, force_call_filtered: bool }

struct Job { seq: u64, region: m2_active::AssemblyRegion, contig: Arc<Vec<u8>>, contig_len: i64 }

fn main() {
    // Log10PairHMM (--pair-hmm-implementation EXACT / ORIGINAL) calls Math.log10 and Math.pow per cell: give it the
    // JVM-identical implementations
    m2_math::log10_pairhmm::set_jvm_math(m2_math::log10_pairhmm::JvmMath { log10: m2_filter::jmath::log10, pow: m2_filter::jmath::pow, log1p: m2_filter::jmath::log1p });
    m2_core::remote::init();
    let r = argv::init().map_err(Into::into).and_then(|()| run());
    m2_core::remote::cleanup();
    if let Err(e) = r { eprintln!("mutect2-rs: error: {e}"); std::process::exit(1); }
}

/// Everything both pipelines (this file and `ext`) set up from the command line before the traversal starts.
pub(crate) struct Pipeline {
    pub traversal: Traversal,
    pub header: Arc<m2_active::MergedHeader>,
    pub ctx: Arc<GenotypingContext>,
    /// `--alleles`
    pub given: Option<Arc<Given>>,
    pub assembly_params: Arc<AssemblyParams>,
    pub lik_params: Arc<LikelihoodParams>,
    /// `##` lines to add to the VCF header (command line, optional annotations)
    pub extra_header_lines: Vec<String>,
}

/// Opens the inputs and resources and builds the parameter structs. `erc`: reference-confidence mode
/// (`MTAC.emitReferenceConfidence != NONE`).
/// `--sequence-dictionary`: GATK validates the master dictionary against the reads and the reference
/// (`GATKTool.validateSequenceDictionaries`: an error without common contigs or with a common contig of another
/// length) and then parses the intervals against it. The VCF header keeps the contigs of the reads (verified
/// against GATK), so apart from the validation the argument changes nothing here.
fn check_master_dictionary(path: &str, reads: &m2_active::SeqDict, skip_validation: bool, intervals: &[String]) -> Res<()> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("A USER ERROR has occurred: Couldn't read file {path}. Error was: {e}"))?;
    let mut master: Vec<(String, i64)> = Vec::new();
    for line in text.lines().filter(|l| l.starts_with("@SQ")) {
        let field = |k: &str| line.split('\t').find_map(|f| f.strip_prefix(k));
        let (Some(n), Some(l)) = (field("SN:"), field("LN:").and_then(|l| l.parse::<i64>().ok())) else { return Err(format!("A USER ERROR has occurred: bad @SQ line in {path}: {line}").into()) };
        master.push((n.to_string(), l));
    }
    if master.is_empty() { return Err(format!("A USER ERROR has occurred: {path} has no @SQ lines (--sequence-dictionary needs a .dict file)").into()); }
    // the intervals are parsed against the master dictionary first
    for spec in intervals {
        for iv in intervals::expand_interval(spec)? {
            if iv.eq_ignore_ascii_case("unmapped") { continue; }
            let len_of = |name: &str| master.iter().find(|m| m.0 == name).map(|m| m.1);
            let ok = len_of(&iv).is_some() || iv.rsplit_once(':').is_some_and(|(c, range)| len_of(c).is_some_and(|len| {
                let nums: Vec<i64> = range.trim_end_matches('+').split('-').filter_map(|x| x.replace(',', "").parse().ok()).collect();
                !nums.is_empty() && nums.iter().all(|&x| x >= 1 && x <= len)
            }));
            if !ok { return Err(format!("A USER ERROR has occurred: Badly formed genome unclippedLoc: Query interval \"{iv}\" is not valid for this input.").into()); }
        }
    }
    if !skip_validation {
        let common: Vec<(&(String, i64), i64)> = master.iter().filter_map(|m| reads.tid(&m.0).map(|t| (m, reads.len(t)))).collect();
        if common.is_empty() { return Err("A USER ERROR has occurred: Input files master sequence dictionary and reads have incompatible contigs: No overlapping contigs found.".into()); }
        if let Some((m, len)) = common.iter().find(|(m, len)| m.1 != *len) {
            return Err(format!("A USER ERROR has occurred: Input files master sequence dictionary and reads have incompatible contigs: Found contigs with the same name but different lengths:\n  contig master sequence dictionary = {} / {}\n  contig reads = {} / {}.", m.0, m.1, m.0, len).into());
        }
    }
    Ok(())
}

pub(crate) fn prepare(args: &cli::Args, erc: bool, log: &dyn Fn(&str)) -> Res<Pipeline> {
    // the header is needed to resolve intervals; open once without intervals, then for real
    let probe = Traversal::new(&args.bams, &args.reference, &[], &args.normals, ActiveParams::default())?;
    for n in &args.normals {
        if !probe.header().samples.contains(n) { return Err(format!("normal sample '{n}' is not in the BAM headers (samples: {:?})", probe.header().samples).into()); }
    }
    if erc && probe.header().samples.len() != 1 {
        // ReferenceConfidenceModel.calculateRefConfidence: Utils.validateArg(readLikelihoods.numberOfSamples() == 1, ...)
        return Err(format!("readLikelihoods must contain exactly one sample but it contained {} (--emit-ref-confidence supports a single sample)", probe.header().samples.len()).into());
    }
    if let Some(d) = &args.sequence_dictionary { check_master_dictionary(d, &probe.header().seq_dict, args.active.skip_dictionary_validation, &[&args.intervals[..], &args.exclude_intervals[..]].concat())?; }
    let resolved = intervals::resolve_with(&args.intervals, &args.exclude_intervals, args.interval_padding, args.interval_exclusion_padding, probe.header(), args.interval_rules)?;
    let locs: Vec<Loc> = resolved.locs;
    side::init(args, &locs, &probe.header().seq_dict.names)?; // [graph]
    flow_cmd::init(args); // [engine-b]
    drop(probe);
    if args.original_alignment_annotation { m2_active::bam_input::original_alignment::enable_tracking(); }
    let mut active_params = ActiveParams { threads: args.threads, ..args.active.clone() };
    active_params.traverse_nothing = resolved.nothing;
    // with a non-default merging rule the list is already sorted and merged the way GATK does it
    active_params.keep_abutting_intervals = args.interval_rules.overlapping_only;
    if erc {
        // getInitialLogOdds(): DEFAULT_GVCF_LOG_10_ODDS; reference-confidence mode also looks at inactive regions
        active_params.initial_tumor_log10_odds = f64::NEG_INFINITY;
        active_params.inactive_region_reads = true;
    }
    if args.read_filter_chain {
        let mut rf = args.read_filters.clone();
        if !args.keep_intervals.is_empty() {
            let probe = Traversal::new(&args.bams, &args.reference, &[], &args.normals, ActiveParams::default())?;
            rf.keep_intervals = intervals::resolve(&args.keep_intervals, &[], 0, 0, probe.header())?;
        }
        let chain = m2_active::read_filters::ReadFilterChain::resolve(&rf).map_err(|e| format!("A USER ERROR has occurred: {e}"))?;
        m2_active::read_filters::aux::set_wanted(&chain.wanted_tags());
        active_params.read_filter_chain = Some(Arc::new(chain));
    }
    for w in &args.warnings { log(&format!("WARN  {w}")); }
    let _ = FILTER_SUMMARY_PARAMS.set(active_params.clone());
    active_params.validate()?;
    let mut traversal = Traversal::new(&args.bams, &args.reference, &locs, &args.normals, active_params)?;
    let header = Arc::new(traversal.header().clone());

    let mut ctx = GenotypingContext::from_header(&header, &args.normals,
        m2_genotype::GenotypingParams { emit_ref_conf: erc, original_alignment_annotation: args.original_alignment_annotation, ..args.genotyping.clone() });
    let mut active_res = ActiveRegionResources::default();
    // Resource VCFs: only the records near the traversal intervals are kept in memory (a genome-wide gnomAD does
    // not fit otherwise). No query reaches further out of an interval than the padded span of an assembly region.
    let resource_windows: Option<Vec<(i32, i64, i64)>> = (!args.intervals.is_empty() || !args.exclude_intervals.is_empty()).then(|| {
        let margin = args.active.assembly_region_padding.max(0) + args.active.max_assembly_region_size as i64 + args.active.max_prob_propagation_distance as i64 + 1000;
        locs.iter().map(|l| (l.tid, (l.start - margin).max(1), l.end + margin)).collect()
    });
    let open_resource = |p: &str| match &resource_windows { Some(w) => VcfSites::open_within(p, &header.seq_dict, w), None => VcfSites::open(p, &header.seq_dict) };
    if let Some(p) = &args.germline {
        let g = Arc::new(open_resource(p)?);
        log(&format!("germline resource: {}", g.describe()));
        active_res.germline_resource = Some(g.clone());
        ctx = ctx.with_germline_resource(g);
    }
    if let Some(p) = &args.pon {
        let g = Arc::new(open_resource(p)?);
        log(&format!("panel of normals: {}", g.describe()));
        active_res.panel_of_normals = Some(g.clone());
        ctx = ctx.with_panel_of_normals(g);
    }
    // --alleles (force-calling)
    let mut given: Option<Arc<Given>> = None;
    if let Some(p) = &args.alleles {
        let g = Arc::new(open_resource(p)?);
        log(&format!("force-calling alleles: {}", g.describe()));
        active_res.given_alleles = Some(g.clone());
        active_res.force_call_filtered = args.force_call_filtered;
        given = Some(Arc::new(Given { sites: g, force_call_filtered: args.force_call_filtered }));
    }
    m3_cmd::init(args, &header, &open_resource)?; // [engine-b]
    if args.germline.is_some() || args.pon.is_some() || args.alleles.is_some() { traversal.set_locus_resources(Some(Box::new(active_res))); }

    let cmdline = format!("##Mutect2RsCommandLine=<ID=mutect2-rs,Version=\"{}\",CommandLine=\"{}\">", env!("CARGO_PKG_VERSION"), std::env::args().collect::<Vec<_>>().join(" ").replace('"', "'"));
    let mut extra_header_lines = if out_cmd::OutOpts::from_env().vcf_command_line { vec![cmdline] } else {
        m2_genotype::vcf::OMIT_SOURCE_LINE.store(true, Ordering::Relaxed);
        Vec::new()
    };
    if args.original_alignment_annotation {
        extra_header_lines.push("##INFO=<ID=OCM,Number=1,Type=Integer,Description=\"Number of alt reads whose original alignment doesn't match the current contig.\">".to_string());
    }
    let (lik_params, assembly_params) = (Arc::new(flow_cmd::lik_params(args, &header)?), Arc::new(flow_cmd::assembly_params(args, &header)?)); // [engine-b]
    Ok(Pipeline { traversal, header, ctx: Arc::new(ctx), given, assembly_params, lik_params, extra_header_lines })
}

/// The traversal parameters of the run, for the read-filter summary.
static FILTER_SUMMARY_PARAMS: std::sync::OnceLock<ActiveParams> = std::sync::OnceLock::new();

/// The read-filter summary GATK logs at the end of the traversal.
pub(crate) fn filter_summary(counts: &m2_active::FilterCounts) -> String {
    match FILTER_SUMMARY_PARAMS.get() { Some(p) => counts.summary_for(p), None => counts.summary() }
}

impl Given {
    /// `givenAlleles` of `callRegion`: the events of the `--alleles` records overlapping the padded span of the region
    pub(crate) fn for_region(given: Option<&Given>, padded_loc: Loc) -> Vec<m2_core::haplotype::Event> {
        match given {
            Some(g) => m2_genotype::given_alleles::given_alleles_for_region(&g.sites, g.force_call_filtered, padded_loc),
            None => Vec::new(),
        }
    }
}

fn run() -> Res<()> {
    if let Some(r) = filter_cmd::dispatch() { return r; }
    if let Some(r) = tools_cmd::dispatch() { return r; }
    if let Some(r) = faa_cmd::dispatch() { return r; }
    if let Some(r) = wdl_cmd::dispatch() { return r; }
    let args = cli::parse_args()?;
    let t0 = Instant::now();
    // [gvcf/bamout] reference-confidence mode and --bam-output run their own (streaming) pipeline
    if args.ext.enabled() { return ext::run(&args, t0); }
    let log = |m: &str| if !args.quiet { eprintln!("[{:8.2}s] {m}", t0.elapsed().as_secs_f64()) };
    let Pipeline { mut traversal, header, ctx, given, assembly_params, lik_params, extra_header_lines } = prepare(&args, false, &log)?;
    let n_samples = header.samples.len();

    // worker pool
    let (job_tx, job_rx) = sync_channel::<Job>(args.threads * 8);
    let job_rx = Arc::new(Mutex::new(job_rx));
    let (res_tx, res_rx) = channel::<(u64, Result<Vec<VariantRecord>, String>)>();
    let stage_ns: Arc<[AtomicU64; 3]> = Arc::new([AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0)]);
    let mut workers = Vec::new();
    for _ in 0..args.threads {
        let (job_rx, res_tx, ctx, ap, lp, stage_ns) = (job_rx.clone(), res_tx.clone(), ctx.clone(), assembly_params.clone(), lik_params.clone(), stage_ns.clone());
        let given = given.clone();
        workers.push(std::thread::Builder::new().stack_size(64 << 20).spawn(move || {
            let mut ws = AssemblyWorkspace::new();
            let mut scratch = LikelihoodScratch::new();
            loop {
                let job = { let g = job_rx.lock().unwrap(); g.recv() };
                let Ok(job) = job else { break };
                let seq = job.seq;
                let loc = job.region.loc;
                let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| call_region(job, n_samples, &ctx, &ap, &lp, &mut ws, &mut scratch, &stage_ns, given.as_deref())));
                let r = r.map_err(|e| {
                    let msg = e.downcast_ref::<String>().cloned().or_else(|| e.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_default();
                    format!("internal error in region {}:{}-{}: {msg}", ctx.seq_dict.name(loc.tid), loc.start, loc.end)
                });
                side::region(seq, &mut ws, &mut scratch); // [graph]
                m3_cmd::region(seq, loc.tid, loc.start); // [engine-b]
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
    let mut region_out = match &args.assembly_region_out {
        Some(p) => { let mut w = BufWriter::new(std::fs::File::create(p)?); m2_active::write_igv_header(&mut w)?; Some(w) }
        None => None,
    };
    for region in &mut traversal {
        let region = region?;
        if let Some(w) = region_out.as_mut() { m2_active::write_igv_region(w, header.seq_dict.name(region.loc.tid), &region.loc, region.is_active)?; }
        // `!originalAssemblyRegion.isActive() || originalAssemblyRegion.size() == 0` (size() is the number of reads:
        // a region that is only active because of --alleles and has no reads makes no calls)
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
    if let Some(mut w) = region_out { w.flush()?; }
    let stats = traversal.stats();
    let t_trav = t0.elapsed().as_secs_f64();

    let mut results: Vec<(u64, Vec<VariantRecord>)> = Vec::with_capacity(seq as usize);
    for (s, r) in res_rx { results.push((s, r?)); }
    for w in workers { w.join().map_err(|_| "worker thread panicked")?; }
    if results.len() as u64 != seq { return Err("lost region results".into()); }
    results.sort_by_key(|r| r.0);

    let out_opts = out_cmd::OutOpts::from_env();
    let mut w = VcfWriter::new(out_opts.create_vcf(&args.output)?, &ctx, out_cmd::contig_assemblies(&args.bams, &header.seq_dict.names).as_deref(), &extra_header_lines)?;
    let mut n = 0usize;
    for (_, recs) in &results { n += recs.len(); w.write_records(recs.iter())?; }
    drop(w.finish()?);
    out_opts.finish_vcf_with_dict(&args.output, out_cmd::best_available_dictionary(args.sequence_dictionary.as_deref(), Some(&args.reference)).as_deref(), None)?;
    write_stats(format!("{}.stats", args.output), stats.callable_sites)?;
    if let Some(p) = &args.f1r2_tar_gz { traversal.write_f1r2(p)?; }
    side::finish()?; // [graph]
    m3_cmd::finish()?; // [engine-b]

    if let Some(p) = &args.timing_json {
        let s = |i: usize| stage_ns[i].load(Ordering::Relaxed) as f64 / 1e9;
        std::fs::write(p, format!("{{\"threads\": {}, \"regions\": {}, \"active_regions\": {}, \"records\": {}, \"callable_sites\": {}, \"reads_processed\": {}, \"traversal_wall_s\": {:.3}, \"total_wall_s\": {:.3}, \"assembly_cpu_s\": {:.3}, \"likelihood_cpu_s\": {:.3}, \"genotyping_cpu_s\": {:.3}}}\n",
            args.threads, stats.regions, stats.active_regions, n, stats.callable_sites, stats.filter_counts.processed, t_trav, t0.elapsed().as_secs_f64(), s(0), s(1), s(2)))?;
    }
    if !args.quiet {
        eprintln!("{}", filter_summary(&stats.filter_counts));
        let s = |i: usize| stage_ns[i].load(Ordering::Relaxed) as f64 / 1e9;
        log(&format!("done: {} regions ({} active), {} records, callable sites {}; traversal wall {:.2}s; worker cpu: assembly {:.2}s, likelihoods {:.2}s, genotyping {:.2}s; threads {}",
            stats.regions, stats.active_regions, n, stats.callable_sites, t_trav, s(0), s(1), s(2), args.threads));
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn call_region(job: Job, n_samples: usize, ctx: &GenotypingContext, ap: &AssemblyParams, lp: &LikelihoodParams, ws: &mut AssemblyWorkspace,
               scratch: &mut LikelihoodScratch, stage_ns: &[AtomicU64; 3], given: Option<&Given>) -> Vec<VariantRecord> {
    let Job { region, contig, contig_len, .. } = job;
    let t = Instant::now();
    let original_padded = region.padded_loc;
    // givenAlleles: the events of the --alleles records overlapping the padded span of the region
    let given_alleles = Given::for_region(given, region.padded_loc);
    let input = RegionInput { loc: region.loc, padded_loc: region.padded_loc, reads: region.reads, sample_count: n_samples };
    let asm = assemble_and_trim_given(input, &contig, contig_len, ap, ws, &mut NoObserver, &given_alleles);
    stage_ns[0].fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
    let Ok(asm) = asm else { return Vec::new() };
    let t = Instant::now();
    let lik = compute_read_likelihoods_with(scratch, &asm.haplotypes, asm.ref_haplotype, asm.padded_reference_loc, asm.reads, n_samples, lp);
    stage_ns[1].fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
    let t = Instant::now();
    let region_input = m2_genotype::RegionInput { padded_reference_loc: asm.padded_reference_loc, full_reference_with_padding: &asm.full_reference_with_padding,
        genotyping_span: asm.genotyping_span, reference_context_window: original_padded, contig_reference: &contig };
    let lik = flow_cmd::after_likelihoods(lik, &region_input, ap, ctx).0; // [engine-b]
    let calls = call_mutations_given(lik, &region_input, ctx, &given_alleles).calls;
    stage_ns[2].fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
    calls
}

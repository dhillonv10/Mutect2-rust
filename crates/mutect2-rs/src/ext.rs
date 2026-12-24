//! Reference-confidence output (`-ERC GVCF` / `-ERC BP_RESOLUTION`) and `--bam-output`: the pipeline used when
//! one of these options is given. It mirrors `run()` of `main.rs` (same traversal, same per-region stages) but
//! streams every region's results, in traversal order, to a sink thread that writes the VCF / GVCF and the
//! bamout - both outputs are independent of the number of worker threads.

use crate::cli::Args;
use crate::{Given, Job, Pipeline, Res};
use m2_assembly::{assemble_and_trim_given, AssemblyObserver, AssemblyParams, AssemblyWorkspace, NoObserver, RegionInput};
use m2_bamout::records::{region_records, AuxSource, ReadAnnotation, RegionBam};
use m2_bamout::{build_header, BamoutHeader, BamoutWriter, WriterType};
use m2_core::haplotype::{Event, Haplotype};
use m2_active::reference::Reference;
use m2_core::types::{Loc, Read};
use m2_genotype::{call_mutations_full, write_stats, CallExtras, GenotypingContext, VariantRecord, VcfWriter};
use m2_likelihood::{compute_read_likelihoods_with, haplotype_alignment_tiebreaking_priority, LikelihoodParams, LikelihoodScratch};
use m2_refconf::{erc_header_lines, finalize_region_for_ref_model, reference_model_for_no_variation, region_with_calls, GvcfBlockCombiner, RefConfItem, ReferenceConfidenceMode,
                 SomaticReferenceConfidenceModel, DEFAULT_GVCF_LOD_BANDS};
use std::collections::{BTreeMap, HashMap};
use std::io::{BufWriter, Write};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::mpsc::{channel, sync_channel};
use std::sync::{Arc, Mutex};
use std::time::Instant;

/// The options handled by this module.
pub struct ExtArgs {
    pub erc: ReferenceConfidenceMode,
    pub lod_bands: Vec<f64>,
    pub bam_output: Option<String>,
    pub bam_writer_type: WriterType,
    pub create_bam_index: bool,
    /// Java runtime whose `HashSet` copy the order of the called-haplotype records follows (see `m2_bamout::java_hash_set_order`)
    pub bamout_java_version: u32,
}

impl Default for ExtArgs {
    fn default() -> Self {
        ExtArgs { erc: ReferenceConfidenceMode::None, lod_bands: DEFAULT_GVCF_LOD_BANDS.to_vec(), bam_output: None, bam_writer_type: WriterType::CalledHaplotypes, create_bam_index: true, bamout_java_version: 21 }
    }
}

impl ExtArgs {
    /// Is the pipeline of this module needed?
    pub fn enabled(&self) -> bool { self.erc != ReferenceConfidenceMode::None || self.bam_output.is_some() }
}

/// What a worker hands to the sink for one region.
struct RegionOut {
    tid: i32,
    padded_start: i64,
    contig: Arc<Vec<u8>>,
    calls: Vec<VariantRecord>,
    items: Vec<RefConfItem>,
    bam: Option<RegionBam>,
}

/// Keeps the reads of the region as `finalizeRegion` left them (`originalAssemblyRegion.getReads()` once
/// `assembleReads` has run), which `referenceModelForNoVariation` needs when the region yields no call.
#[derive(Default)]
struct FinalizedReads(Option<Vec<Read>>);
impl AssemblyObserver for FinalizedReads {
    fn assembled(&mut self, finalized_reads: &[Read], _padded_reference_loc: Loc, _haplotypes: &[Haplotype], _events: &[Event]) { self.0 = Some(finalized_reads.to_vec()); }
}

struct BamCtx {
    writer_type: WriterType,
    jdk19_or_later: bool,
    header: Arc<m2_active::MergedHeader>,
    bam_header: Arc<BamoutHeader>,
    source: AuxSource,
}

struct Worker {
    ws: AssemblyWorkspace,
    scratch: LikelihoodScratch,
    model: SomaticReferenceConfidenceModel,
    bam: Option<BamCtx>,
    /// `--assembly-region-padding`
    assembly_region_padding: i64,
}

#[allow(clippy::too_many_arguments)]
fn call_region_ext(job: Job, n_samples: usize, ctx: &GenotypingContext, ap: &AssemblyParams, lp: &LikelihoodParams, w: &mut Worker, stage_ns: &[AtomicU64; 3], given: Option<&Given>) -> Result<RegionOut, String> {
    let Job { region, contig, contig_len, .. } = job;
    let erc = ctx.params.emit_ref_conf;
    let mut out = RegionOut { tid: region.loc.tid, padded_start: region.padded_loc.start, contig: contig.clone(), calls: Vec::new(), items: Vec::new(), bam: None };
    let t = Instant::now();
    if !region.is_active || region.reads.is_empty() {
        // callRegion: `!isActive() || size() == 0` -> referenceModelForNoVariation(originalAssemblyRegion), which
        // finalizes the (not yet finalized) region without using soft clips
        if erc {
            let finalized = finalize_region_for_ref_model(&region.reads, region.padded_loc);
            reference_model_for_no_variation(&mut w.model, &finalized, region.loc, &contig, &mut out.items);
            stage_ns[2].fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
        }
        return Ok(out);
    }
    let (original_loc, original_padded) = (region.loc, region.padded_loc);
    let mut finalized = FinalizedReads::default();
    // givenAlleles (--alleles)
    let given_alleles = Given::for_region(given, region.padded_loc);
    let input = RegionInput { loc: region.loc, padded_loc: region.padded_loc, reads: region.reads, sample_count: n_samples };
    let asm = if erc { assemble_and_trim_given(input, &contig, contig_len, ap, &mut w.ws, &mut finalized, &given_alleles) } else { assemble_and_trim_given(input, &contig, contig_len, ap, &mut w.ws, &mut NoObserver, &given_alleles) };
    stage_ns[0].fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
    let asm = match asm {
        Ok(asm) => asm,
        Err(_) => {
            // no variation after trimming / in the trimmed haplotypes
            if erc {
                let t = Instant::now();
                reference_model_for_no_variation(&mut w.model, finalized.0.as_deref().unwrap_or(&[]), original_loc, &contig, &mut out.items);
                stage_ns[2].fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
            }
            return Ok(out);
        }
    };
    drop(finalized);
    let t = Instant::now();
    let lik = compute_read_likelihoods_with(&mut w.scratch, &asm.haplotypes, asm.ref_haplotype, asm.padded_reference_loc, asm.reads, n_samples, lp);
    stage_ns[1].fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
    let t = Instant::now();
    // [engine-b] flow mode: haplotype uncollapsing and allele filtering; the bamout lists the haplotypes before the filter
    let region_input = m2_genotype::RegionInput {
        padded_reference_loc: asm.padded_reference_loc,
        full_reference_with_padding: &asm.full_reference_with_padding,
        genotyping_span: asm.genotyping_span,
        reference_context_window: original_padded,
        contig_reference: &contig,
    };
    // the HC tag of the bamout reads is set by realignReadsToTheirBestHaplotype, before these steps change the haplotypes
    let flow_hc: Option<Vec<Option<i32>>> = (w.bam.is_some() && crate::flow_cmd::changes_haplotypes(ap, ctx)).then(|| lik.best_alleles_breaking_ties_with(haplotype_alignment_tiebreaking_priority).iter()
        .map(|best| best.is_informative().then(|| lik.alleles()[best.allele_index.expect("best haplotype")].java_hash_code())).collect());
    let (lik, flow_haplotypes) = crate::flow_cmd::after_likelihoods(lik, &region_input, ap, ctx);
    let bam_haplotypes: &[m2_core::haplotype::Haplotype] = flow_haplotypes.as_deref().unwrap_or(&asm.haplotypes);
    let bam_haplotype_index: Option<Vec<usize>> = (w.bam.is_some() && flow_haplotypes.is_some()).then(|| crate::flow_cmd::haplotype_indices(bam_haplotypes, lik.alleles()));

    // what the bamout needs from the likelihoods before the genotyping engine consumes them
    let mut bam_reads: Option<(Vec<Vec<Read>>, Vec<Vec<ReadAnnotation>>)> = None;
    if w.bam.is_some() {
        let reads: Vec<Vec<Read>> = (0..n_samples).map(|s| lik.sample_evidence(s).to_vec()).collect();
        let mut annos: Vec<Vec<ReadAnnotation>> = reads.iter().map(|r| Vec::with_capacity(r.len())).collect();
        // realignReadsToTheirBestHaplotype (HC of informative reads) and annotateReadLikelihoodsWithRegions (AR)
        // look at the same best haplotypes: the realignment does not change the likelihoods
        for (k, best) in lik.best_alleles_breaking_ties_with(haplotype_alignment_tiebreaking_priority).into_iter().enumerate() {
            let h = &lik.alleles()[best.allele_index.expect("best haplotype")];
            annos[best.sample_index].push(ReadAnnotation {
                haplotype_hash: match &flow_hc { Some(hc) => hc[k], None => best.is_informative().then(|| h.java_hash_code()) },
                alignment_region: h.genome_location.unwrap_or(asm.genotyping_padded_span),
                supported_alleles: Vec::new(),
            });
        }
        bam_reads = Some((reads, annos));
    }
    // readLikelihoods.sampleEvidence(0) for the pileups of calculateRefConfidence
    let likelihood_reads: Vec<Read> = if erc { lik.sample_evidence(0).to_vec() } else { Vec::new() };

    let mut extras = CallExtras::default();
    let called = call_mutations_full(lik, &region_input, ctx, w.bam.is_some().then_some(&mut extras), &given_alleles);

    if let (Some(bam), Some((reads, mut annos))) = (w.bam.as_mut(), bam_reads) {
        if !extras.supported_alleles.is_empty() {
            let mut index: HashMap<u64, (usize, usize)> = HashMap::new();
            for (s, rs) in reads.iter().enumerate() { for (i, r) in rs.iter().enumerate() { index.insert(r.id, (s, i)); } }
            for (id, start, allele) in &extras.supported_alleles {
                if let Some(&(s, i)) = index.get(id) { annos[s][i].supported_alleles.push((*start, *allele)); }
            }
        }
        bam.source.contig_reference = Some(contig.clone()); // [graph] MZ of reads without NM
        if let Some(index) = &bam_haplotype_index { for c in extras.called_haplotypes_in_order.iter_mut() { *c = index[*c]; } } // [engine-b]
        out.bam = Some(region_records(bam.writer_type, bam.jdk19_or_later, bam_haplotypes, &extras.called_haplotypes_in_order, asm.padded_reference_loc, asm.genotyping_span, &reads, &annos,
                                      original_padded, &bam.header, &bam.bam_header, &mut bam.source)?);
    }

    if erc {
        if called.calls.is_empty() {
            // !containsCalls(calledHaplotypes)
            reference_model_for_no_variation(&mut w.model, &asm.original_reads, asm.original_loc, &contig, &mut out.items);
        } else {
            let gps = asm.genotyping_padded_span;
            let ref_haplotype_bases = &contig[(gps.start - 1) as usize..gps.end as usize];
            out.items = region_with_calls(&mut w.model, asm.original_loc, asm.original_padded_loc, &asm.original_reads, asm.genotyping_span, gps, ref_haplotype_bases, &likelihood_reads,
                                          called.calls, w.assembly_region_padding, contig_len, &contig);
        }
    } else {
        out.calls = called.calls;
    }
    stage_ns[2].fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
    Ok(out)
}

/// `run()` of `main.rs` for reference-confidence mode and / or `--bam-output`.
pub fn run(args: &Args, t0: Instant) -> Res<()> {
    let x = &args.ext;
    let erc = x.erc != ReferenceConfidenceMode::None;
    let log = |m: &str| if !args.quiet { eprintln!("[{:8.2}s] {m}", t0.elapsed().as_secs_f64()) };

    let Pipeline { mut traversal, header, ctx, given, assembly_params, lik_params, extra_header_lines } = crate::prepare(args, erc, &log)?;
    let n_samples = header.samples.len();
    let min_af = args.genotyping.min_af;

    // ---- bamout ----
    let bam_header: Option<Arc<BamoutHeader>> = match &x.bam_output {
        None => None,
        Some(_) => {
            let texts = m2_bamout::header::read_header_texts(&args.bams)?;
            Some(Arc::new(build_header(&texts, x.bam_writer_type.writes_haplotypes())?))
        }
    };
    let bam_writer = match (&x.bam_output, &bam_header) {
        (Some(p), Some(h)) => Some(BamoutWriter::create(p, h, x.create_bam_index)?),
        _ => None,
    };

    // ---- VCF header ----
    let mut extra_header = erc_header_lines(x.erc, &x.lod_bands)?;
    extra_header.extend(extra_header_lines);
    let out_opts = crate::out_cmd::OutOpts::from_env();
    let vcf = VcfWriter::new(out_opts.create_vcf(&args.output)?, &ctx, crate::out_cmd::contig_assemblies(&args.bams, &header.seq_dict.names).as_deref(), &extra_header)?;
    let mut combiner = if erc { Some(GvcfBlockCombiner::new(x.erc, &x.lod_bands, header.seq_dict.names.clone())?) } else { None };

    // ---- worker pool ----
    let (job_tx, job_rx) = sync_channel::<Job>(args.threads * 8);
    let job_rx = Arc::new(Mutex::new(job_rx));
    let (res_tx, res_rx) = channel::<(u64, Result<RegionOut, String>)>();
    let stage_ns: Arc<[AtomicU64; 3]> = Arc::new([AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0)]);
    let mut workers = Vec::new();
    for _ in 0..args.threads {
        let (job_rx, res_tx, ctx, ap, lp, stage_ns) = (job_rx.clone(), res_tx.clone(), ctx.clone(), assembly_params.clone(), lik_params.clone(), stage_ns.clone());
        let (header, bam_header, bams, writer_type, given) = (header.clone(), bam_header.clone(), args.bams.clone(), x.bam_writer_type, given.clone());
        let reference = args.reference.clone();
        let assembly_region_padding = traversal.params().assembly_region_padding as i64;
        let jdk19_or_later = x.bamout_java_version >= 19;
        workers.push(std::thread::Builder::new().stack_size(64 << 20).spawn(move || {
            let bam = match bam_header {
                None => None,
                Some(bam_header) => match AuxSource::open_with_reference(&bams, &header, Some(&reference)) {
                    Ok(mut source) => { source.mismatch_tag = crate::side::mismatch_tag(); Some(BamCtx { writer_type, jdk19_or_later, header: header.clone(), bam_header, source }) } // [graph] MZ
                    Err(e) => { let _ = res_tx.send((u64::MAX, Err(e))); return; }
                },
            };
            let mut w = Worker { ws: AssemblyWorkspace::new(), scratch: LikelihoodScratch::new(), model: SomaticReferenceConfidenceModel::new(min_af), bam, assembly_region_padding };
            loop {
                let job = { let g = job_rx.lock().unwrap(); g.recv() };
                let Ok(job) = job else { break };
                let seq = job.seq;
                let loc = job.region.loc;
                let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| call_region_ext(job, n_samples, &ctx, &ap, &lp, &mut w, &stage_ns, given.as_deref())));
                let r = match r {
                    Ok(r) => r,
                    Err(e) => {
                        let msg = e.downcast_ref::<String>().cloned().or_else(|| e.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_default();
                        Err(format!("internal error in region {}:{}-{}: {msg}", ctx.seq_dict.name(loc.tid), loc.start, loc.end))
                    }
                };
                crate::side::region(seq, &mut w.ws, &mut w.scratch); // [graph]
                crate::m3_cmd::region(seq, loc.tid, loc.start); // [engine-b]
                if res_tx.send((seq, r)).is_err() { break; }
            }
        })?);
    }

    // only the workers hold the job receiver: if they all stop (a failed start, a failed output), sending a job fails
    // instead of blocking forever
    drop(job_rx);

    // ---- sink: results in traversal order -> VCF / GVCF and bamout ----
    let hdr = header.clone();
    let sink = std::thread::Builder::new().spawn(move || -> Result<(u64, u64), String> {
        let mut out = vcf.finish().map_err(|e| e.to_string())?;
        let contig_names = header.seq_dict.names.clone();
        let mut bam_writer = bam_writer;
        let mut pending: BTreeMap<u64, RegionOut> = BTreeMap::new();
        let mut next = 0u64;
        let mut n_records = 0u64;
        for (seq, r) in res_rx {
            pending.insert(seq, r?);
            while let Some(r) = pending.remove(&next) {
                next += 1;
                match combiner.as_mut() {
                    Some(c) => c.submit(&mut out, r.tid, &r.items, &r.contig).map_err(|e| e.to_string())?,
                    None => {
                        for rec in &r.calls {
                            n_records += 1;
                            writeln!(out, "{}", m2_genotype::vcf::format_record(rec, &contig_names[rec.tid as usize])).map_err(|e| e.to_string())?;
                        }
                    }
                }
                if let (Some(w), Some(b)) = (bam_writer.as_mut(), r.bam) { w.add_region(b, (r.tid, r.padded_start))?; }
            }
        }
        if !pending.is_empty() { return Err("lost region results".to_string()); }
        if let Some(c) = combiner.as_mut() {
            c.finish(&mut out).map_err(|e| e.to_string())?;
            n_records = c.records;
        }
        out.flush().map_err(|e| e.to_string())?;
        drop(out);
        let bam_records = match bam_writer { Some(w) => w.finish()?, None => 0 };
        Ok((n_records, bam_records))
    })?;

    // ---- traversal on this thread ----
    let mut reference = Reference::open(&args.reference)?;
    let mut cur: Option<(i32, Arc<Vec<u8>>)> = None;
    let mut seq = 0u64;
    let mut last_log = Instant::now();
    let empty_tlod = m2_math::mathutils::log_to_log10(SomaticReferenceConfidenceModel::new(min_af).log_likelihood_ratio(0, &[]));
    let mut failed = false;
    let mut region_out = match &args.assembly_region_out {
        Some(p) => { let mut w = BufWriter::new(std::fs::File::create(p)?); m2_active::write_igv_header(&mut w)?; Some(w) }
        None => None,
    };
    for region in &mut traversal {
        let region = region?;
        if let Some(w) = region_out.as_mut() { m2_active::write_igv_region(w, hdr.seq_dict.name(region.loc.tid), &region.loc, region.is_active)?; }
        if !erc && (!region.is_active || region.reads.is_empty()) { continue; }
        let tid = region.loc.tid;
        if cur.as_ref().map(|c| c.0) != Some(tid) {
            let name = hdr.seq_dict.name(tid).to_string();
            let rtid = reference.dict().tid(&name).ok_or_else(|| format!("contig {name} is not in the reference"))?;
            if reference.dict().len(rtid) != hdr.seq_dict.len(tid) { return Err(format!("contig {name} has different lengths in the BAM header and the reference").into()); }
            cur = Some((tid, reference.contig(rtid)?));
        }
        if !args.quiet && last_log.elapsed().as_secs() >= 10 {
            log(&format!("at {}:{}  ({} regions)", hdr.seq_dict.name(tid).to_string(), region.loc.start, seq));
            last_log = Instant::now();
        }
        let contig = cur.as_ref().unwrap().1.clone();
        if region.reads.is_empty() {
            // nothing to compute for a region without reads: every site has an empty pileup
            let r = RegionOut { tid, padded_start: region.padded_loc.start, contig, calls: Vec::new(), bam: None,
                                items: vec![RefConfItem::EmptyRun { start: region.loc.start, end: region.loc.end, tlod: empty_tlod }] };
            crate::side::none(seq); // [graph]
            crate::m3_cmd::none(seq); // [engine-b]
            if res_tx.send((seq, Ok(r))).is_err() { failed = true; break; }
        } else if job_tx.send(Job { seq, contig_len: hdr.seq_dict.len(tid), region, contig }).is_err() { failed = true; break; }
        seq += 1;
    }
    drop(job_tx);
    drop(res_tx);
    let stats = traversal.stats();
    let t_trav = t0.elapsed().as_secs_f64();
    for w in workers { w.join().map_err(|_| "worker thread panicked")?; }
    let (n, bam_records) = sink.join().map_err(|_| "output thread panicked")??;
    if failed { return Err("worker pool died".into()); }
    out_opts.finish_vcf_with_dict(&args.output, crate::out_cmd::best_available_dictionary(args.sequence_dictionary.as_deref(), Some(&args.reference)).as_deref(), None)?;
    out_opts.finish_bam(x.bam_output.as_ref())?;
    write_stats(format!("{}.stats", args.output), stats.callable_sites)?;
    if let Some(p) = &args.f1r2_tar_gz { traversal.write_f1r2(p)?; }
    crate::side::finish()?; // [graph]
    crate::m3_cmd::finish()?; // [engine-b]

    if let Some(p) = &args.timing_json {
        let s = |i: usize| stage_ns[i].load(Ordering::Relaxed) as f64 / 1e9;
        std::fs::write(p, format!("{{\"threads\": {}, \"regions\": {}, \"active_regions\": {}, \"records\": {}, \"bamout_records\": {}, \"callable_sites\": {}, \"reads_processed\": {}, \"traversal_wall_s\": {:.3}, \"total_wall_s\": {:.3}, \"assembly_cpu_s\": {:.3}, \"likelihood_cpu_s\": {:.3}, \"genotyping_cpu_s\": {:.3}}}\n",
            args.threads, stats.regions, stats.active_regions, n, bam_records, stats.callable_sites, stats.filter_counts.processed, t_trav, t0.elapsed().as_secs_f64(), s(0), s(1), s(2)))?;
    }
    if !args.quiet {
        eprintln!("{}", crate::filter_summary(&stats.filter_counts));
        let s = |i: usize| stage_ns[i].load(Ordering::Relaxed) as f64 / 1e9;
        log(&format!("done: {} regions ({} active), {} records, {} bamout records, callable sites {}; traversal wall {:.2}s; worker cpu: assembly {:.2}s, likelihoods {:.2}s, genotyping {:.2}s; threads {}",
            stats.regions, stats.active_regions, n, bam_records, stats.callable_sites, t_trav, s(0), s(1), s(2), args.threads));
    }
    Ok(())
}

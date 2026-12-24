//! [graph] Debug side outputs of the assembly and likelihood engines, written in region order whatever the number
//! of threads: `--pair-hmm-results-file`, `--graph-output`, `--debug-assembly-variants-out`; and the traversal
//! intervals the bamout needs for the `MZ` tag of `--pileup-detection`.

use std::collections::BTreeMap;
use std::io::{BufWriter, Write};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, OnceLock};

use m2_assembly::linked::JavaPriorityQueue;
use m2_assembly::AssemblyWorkspace;
use m2_core::types::Loc;
use m2_likelihood::LikelihoodScratch;

type Res<T> = Result<T, Box<dyn std::error::Error>>;

/// The paths as given on the command line.
#[derive(Clone, Debug, Default)]
pub struct SideArgs {
    pub graph_output: Option<String>,
    pub pair_hmm_results_file: Option<String>,
    pub debug_assembly_variants_out: Option<String>,
}

/// (contig index, start, VCF line)
type EventLine = (i32, i64, String);
type EventQueue = JavaPriorityQueue<EventLine, fn(&EventLine, &EventLine) -> std::cmp::Ordering>;

#[derive(Default)]
struct RegionSide { hmm: String, graph: Option<String>, events: Vec<EventLine> }

struct State {
    next: u64,
    pending: BTreeMap<u64, RegionSide>,
    hmm: Option<BufWriter<std::fs::File>>,
    /// path and the graphs of the last assembled region so far
    graph: Option<(String, Option<String>)>,
    events: Option<(BufWriter<std::fs::File>, EventQueue)>,
    error: Option<String>,
    contigs: Vec<String>,
}

static ENABLED: AtomicBool = AtomicBool::new(false);
static STATE: Mutex<Option<State>> = Mutex::new(None);
static MISMATCH_TAG: OnceLock<m2_bamout::records::MismatchTag> = OnceLock::new();

/// Called once by `main::prepare`.
pub fn init(args: &crate::cli::Args, intervals: &[Loc], contigs: &[String]) -> Res<()> {
    if args.assembly.pileup.use_pileup_detection {
        let mut locs = intervals.to_vec();
        locs.sort_by_key(|l| (l.tid, l.start));
        let _ = MISMATCH_TAG.set(m2_bamout::records::MismatchTag { intervals: Arc::new(locs) });
    }
    let s = &args.side;
    if s.graph_output.is_none() && s.pair_hmm_results_file.is_none() && s.debug_assembly_variants_out.is_none() { return Ok(()); }
    let create = |p: &String| -> Res<BufWriter<std::fs::File>> { Ok(BufWriter::new(std::fs::File::create(p).map_err(|e| format!("cannot create {p}: {e}"))?)) };
    let hmm = match &s.pair_hmm_results_file {
        // PairHMM.initialize: the header line has no line terminator; every result starts with one
        Some(p) => { let mut w = create(p)?; w.write_all(b"# hap-bases read-bases read-qual read-ins-qual read-del-qual gcp expected-result")?; Some(w) }
        None => None,
    };
    let events = match &s.debug_assembly_variants_out {
        // writer.writeHeader(new VCFHeader())
        Some(p) => {
            let mut w = create(p)?;
            w.write_all(b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")?;
            // new PriorityQueue<>(200, new VariantContextComparator(dictionary)): contig index, then start
            let cmp: fn(&EventLine, &EventLine) -> std::cmp::Ordering = |a, b| (a.0, a.1).cmp(&(b.0, b.1));
            Some((w, JavaPriorityQueue::new(cmp)))
        }
        None => None,
    };
    // (GATK creates the graph file when the first region is assembled)
    *STATE.lock().unwrap() = Some(State { next: 0, pending: BTreeMap::new(), hmm, graph: s.graph_output.clone().map(|p| (p, None)), events, error: None, contigs: contigs.to_vec() });
    ENABLED.store(true, Ordering::Relaxed);
    Ok(())
}

/// The `MZ` tag settings for the bamout (`--pileup-detection` only).
pub fn mismatch_tag() -> Option<m2_bamout::records::MismatchTag> { MISMATCH_TAG.get().cloned() }

/// Called by a worker after each region with the sequence number of the region.
#[inline]
pub fn region(seq: u64, ws: &mut AssemblyWorkspace, scratch: &mut LikelihoodScratch) {
    if !ENABLED.load(Ordering::Relaxed) { return; }
    let events = ws.debug_events.take().unwrap_or_default();
    let mut guard = STATE.lock().unwrap();
    let Some(state) = guard.as_mut() else { return };
    let events = events.iter().map(|e| {
        let line = format!("{}\t{}\t.\t{}\t{}\t.\t.\t.\n", state.contigs[e.tid as usize], e.start, String::from_utf8_lossy(&e.ref_allele), String::from_utf8_lossy(&e.alt_allele));
        (e.tid, e.start, line)
    }).collect();
    state.pending.insert(seq, RegionSide { hmm: std::mem::take(&mut scratch.engine.results_text), graph: ws.graph_text.take(), events });
    state.drain();
}

/// A region that never reaches a worker.
#[inline]
pub fn none(seq: u64) {
    if !ENABLED.load(Ordering::Relaxed) { return; }
    if let Some(state) = STATE.lock().unwrap().as_mut() { state.pending.insert(seq, RegionSide::default()); state.drain(); }
}

impl State {
    fn drain(&mut self) {
        while let Some(r) = self.pending.remove(&self.next) {
            self.next += 1;
            if let Err(e) = self.write(r) { self.error.get_or_insert(e.to_string()); }
        }
    }
    fn write(&mut self, r: RegionSide) -> std::io::Result<()> {
        if let Some(w) = self.hmm.as_mut() { w.write_all(r.hmm.as_bytes())?; }
        // printGraphs: `new PrintStream(graphOutputPath)` for every assembled region, the file keeps the last one
        if let (Some(g), Some(text)) = (self.graph.as_mut(), r.graph) { g.1 = Some(text); }
        if let Some((w, queue)) = self.events.as_mut() {
            // ReadThreadingAssembler.addAssembledVariantsToEventMapOutput: once the queue holds 300 records, the first
            // 200 of its backing array are written before every further record is added (nothing is ever removed)
            for e in r.events {
                if queue.len() >= 300 { for old in queue.as_slice().iter().take(200) { w.write_all(old.2.as_bytes())?; } }
                queue.add(e);
            }
        }
        Ok(())
    }
}

/// Called once at the end of the run.
pub fn finish() -> Res<()> {
    if !ENABLED.load(Ordering::Relaxed) { return Ok(()); }
    let Some(mut state) = STATE.lock().unwrap().take() else { return Ok(()) };
    if let Some(e) = state.error.take() { return Err(format!("writing a debug output failed: {e}").into()); }
    if !state.pending.is_empty() { return Err("lost region side outputs".into()); }
    if let Some(mut w) = state.hmm.take() { w.flush()?; }
    if let Some((path, Some(text))) = state.graph.take() { std::fs::write(&path, text).map_err(|e| format!("cannot create {path}: {e}"))?; }
    if let Some((mut w, queue)) = state.events.take() {
        // Mutect2Engine.shutdown: assembledEventMapVariants.forEach(writer::add)
        for e in queue.as_slice() { w.write_all(e.2.as_bytes())?; }
        w.flush()?;
    }
    Ok(())
}

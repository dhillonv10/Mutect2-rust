//! [engine-b] `--mutect3-dataset` and its options: the command-line side of `m2_genotype::mutect3`.
//!
//! The genotyping workers collect the data of their calls; this module writes them in region order (the labels of
//! `--mutect3-training-mode` depend on the calls before), so the files are the same for every `--threads`.
//!
//! It also owns the life cycle of `m2_core::read_tags` (the read tags of `--mutect3-dataset-mode ULTIMA` and
//! `--pileup-detection-bad-read-tolerance`): turned on in [`init`], trimmed as the regions finish.

use m2_active::MergedHeader;
use m2_genotype::mutect3::{self, Datum, Writer};
use m2_genotype::VcfSites;
use std::collections::BTreeMap;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Mutex;

type Res<T> = Result<T, Box<dyn std::error::Error>>;

/// The `--mutect3-*` arguments.
#[derive(Clone, Debug)]
pub struct M3Args {
    /// `--mutect3-dataset`
    pub dataset: Option<String>,
    /// `--mutect3-training-mode`
    pub training_mode: bool,
    /// `--mutect3-ref-downsample` / `--mutect3-alt-downsample`
    pub ref_downsample: i32,
    pub alt_downsample: i32,
    /// `--mutect3-non-artifact-ratio`
    pub non_artifact_ratio: i32,
    /// `--mutect3-dataset-mode ULTIMA`
    pub ultima: bool,
    /// `--mutect3-training-truth`
    pub training_truth: Option<String>,
}

impl Default for M3Args {
    fn default() -> Self { M3Args { dataset: None, training_mode: false, ref_downsample: 10, alt_downsample: 20, non_artifact_ratio: 1, ultima: false, training_truth: None } }
}

struct State {
    writer: Writer<BufWriter<std::fs::File>>,
    contigs_table: PathBuf,
    /// the contigs of the best available sequence dictionary
    contigs: Vec<String>,
    /// contig index of the reads' header -> index in `contigs` (-1: not there)
    contig_index: Vec<i32>,
    read_groups_table: PathBuf,
    read_groups: Vec<String>,
    pending: BTreeMap<u64, Vec<Datum>>,
    next: u64,
    error: Option<String>,
}

static ENABLED: AtomicBool = AtomicBool::new(false);
static STATE: Mutex<Option<State>> = Mutex::new(None);

fn ultima_tags(read: &m2_core::types::Read) -> (Option<i32>, Option<f32>) {
    let t = m2_core::read_tags::get(&read.name, read.flags, read.tid, read.start);
    (t.si, t.rq)
}

/// `PileupDetectionArgs::read_tags`: the NM tag of a read and whether it has an SA tag.
pub fn pileup_tags(read: &m2_core::types::Read) -> (Option<i32>, bool) {
    let t = m2_core::read_tags::get(&read.name, read.flags, read.tid, read.start);
    (t.nm, t.has_sa)
}

/// The regions that are done, to trim `m2_core::read_tags` behind them: (next sequence number, finished later ones).
static PROGRESS: Mutex<(u64, BTreeMap<u64, Option<(i32, i64)>>)> = Mutex::new((0, BTreeMap::new()));

fn progress(seq: u64, loc: Option<(i32, i64)>) {
    if m2_core::read_tags::wanted() == 0 { return; }
    let mut guard = PROGRESS.lock().unwrap();
    guard.1.insert(seq, loc);
    let mut last = None;
    loop {
        let next = guard.0;
        let Some(loc) = guard.1.remove(&next) else { break };
        guard.0 += 1;
        if loc.is_some() { last = loc; }
    }
    drop(guard);
    // every region before this one is done: the reads far behind it are not needed any more
    if let Some((tid, start)) = last { m2_core::read_tags::evict_before(tid, start - 100_000); }
}

/// Called once by `main::prepare`. `open_vcf` opens a resource VCF restricted to the traversal intervals.
pub fn init(args: &crate::cli::Args, header: &MergedHeader, open_vcf: &dyn Fn(&str) -> std::io::Result<VcfSites>) -> Res<()> {
    if args.assembly.pileup.use_pileup_detection && args.assembly.pileup.bad_read_threshold > 0.0 { m2_core::read_tags::want(m2_core::read_tags::PILEUP); }
    let a = &args.m3;
    // SomaticGenotypingEngine: Utils.validateArg(!(MTAC.mutect3Dataset == null && MTAC.mutect3TrainingDataMode), ...)
    if a.dataset.is_none() && a.training_mode { return Err("java.lang.IllegalArgumentException: No dataset file specified for Mutect3 training data mode.".into()); }
    let Some(path) = &a.dataset else { return Ok(()) };
    let create = |p: &Path| std::fs::File::create(p).map_err(|_| "A USER ERROR has occurred: Bad input: Could not create dataset file writer".to_string());
    let sibling = |name: &str| -> PathBuf { match Path::new(path).parent() { Some(d) => d.join(name), None => PathBuf::from(name) } };
    let (contigs_table, read_groups_table) = (sibling("contigs.table"), sibling("read-groups.table"));
    let out = create(Path::new(path))?;
    create(&contigs_table)?;
    create(&read_groups_table)?;
    let truth = match &a.training_truth { Some(p) => Some(open_vcf(p).map_err(|e| format!("cannot read {p}: {e}"))?), None => None };
    if a.ultima { m2_core::read_tags::want(m2_core::read_tags::ULTIMA); }
    // the read and alt limits are lists lengths in GATK: a negative limit fails in `subList`; zero keeps no read
    let limit = |x: i32, name: &str| -> Res<usize> { usize::try_from(x).map_err(|_| format!("--{name} must not be negative").into()) };
    let (max_ref_count, max_alt_count) = (limit(a.ref_downsample, "mutect3-ref-downsample")?, limit(a.alt_downsample, "mutect3-alt-downsample")?);
    let non_artifact_ratio = limit(a.non_artifact_ratio, "mutect3-non-artifact-ratio")?;
    // GATKTool.getBestAvailableSequenceDictionary(): --sequence-dictionary, else the reference's dictionary
    let contigs: Vec<String> = match &args.sequence_dictionary {
        Some(path) => std::fs::read_to_string(path)?.lines().filter(|l| l.starts_with("@SQ")).filter_map(|l| l.split('\t').find_map(|f| f.strip_prefix("SN:")).map(str::to_string)).collect(),
        None => m2_active::reference::Reference::open(&args.reference)?.dict().names.clone(),
    };
    // sequenceDictionary.getSequenceIndex(vc.getContig())
    let contig_index: Vec<i32> = header.seq_dict.names.iter().map(|n| contigs.iter().position(|c| c == n).map_or(-1, |i| i as i32)).collect();
    mutect3::configure(mutect3::Config { training_mode: a.training_mode, max_ref_count, max_alt_count, ultima: a.ultima, truth, ultima_tags: a.ultima.then_some(ultima_tags as fn(&m2_core::types::Read) -> (Option<i32>, Option<f32>)) });
    *STATE.lock().unwrap() = Some(State {
        writer: Writer::new(BufWriter::new(out), a.training_mode, max_alt_count, non_artifact_ratio),
        contigs_table, contigs, contig_index,
        read_groups_table, read_groups: header.read_groups.iter().map(|r| r.id.clone()).collect(),
        pending: BTreeMap::new(), next: 0, error: None,
    });
    ENABLED.store(true, Ordering::Release);
    Ok(())
}

/// Called by a worker after it has genotyped region `seq` (`loc_start`: the start of the region on `tid`).
pub fn region(seq: u64, tid: i32, loc_start: i64) {
    progress(seq, Some((tid, loc_start)));
    if !ENABLED.load(Ordering::Relaxed) { return; }
    let data = mutect3::take_pending();
    if let Some(state) = STATE.lock().unwrap().as_mut() { state.pending.insert(seq, data); state.drain(); }
}

/// A region that is not genotyped.
pub fn none(seq: u64) {
    progress(seq, None);
    if !ENABLED.load(Ordering::Relaxed) { return; }
    if let Some(state) = STATE.lock().unwrap().as_mut() { state.pending.insert(seq, Vec::new()); state.drain(); }
}

impl State {
    fn drain(&mut self) {
        while let Some(data) = self.pending.remove(&self.next) {
            self.next += 1;
            for mut d in data {
                d.contig_index = self.contig_index[d.contig_index as usize];
                if let Err(e) = self.writer.add(&d) { self.error.get_or_insert(e.to_string()); }
            }
        }
    }
}

/// `Mutect3DatasetEngine.close()`
pub fn finish() -> Res<()> {
    if !ENABLED.load(Ordering::Relaxed) { return Ok(()); }
    let Some(mut state) = STATE.lock().unwrap().take() else { return Ok(()) };
    if let Some(e) = state.error.take() { return Err(format!("writing the Mutect3 dataset failed: {e}").into()); }
    if !state.pending.is_empty() { return Err("lost Mutect3 data of a region".into()); }
    state.writer.finish()?;
    let mut w = BufWriter::new(std::fs::File::create(&state.contigs_table)?);
    for (i, name) in state.contigs.iter().enumerate() { writeln!(w, "{name}\t{i}")?; }
    w.flush()?;
    // readGroupIndices is a HashMap<String, Integer>
    let names: Vec<&str> = state.read_groups.iter().map(|s| s.as_str()).collect();
    let mut w = BufWriter::new(std::fs::File::create(&state.read_groups_table)?);
    for i in mutect3::java_string_set_order(&names) { writeln!(w, "{}\t{i}", names[i])?; }
    w.flush()?;
    Ok(())
}

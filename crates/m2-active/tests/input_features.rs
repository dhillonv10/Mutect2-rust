//! CRAM / bgzip-FASTA input, F1R2 collection, the force-active hook and the input checks, on the small fixtures
//! in `tests/data/mini` (see `make_fixtures.py` there). Everything in `tests/data/mini/expected` was written by
//! GATK 4.6.1.0 run on the same fixtures (`expected/README.txt`).

use m2_active::{write_igv_header, write_igv_region, AssemblyRegion, F1r2Params, ForcedSites, Loc, LocusResources, Params, Traversal, TraversalStats};
use std::collections::BTreeMap;
use std::io::Read as _;
use std::path::{Path, PathBuf};

const NORMAL: &str = "synthetic.challenge.set4.normal";

fn mini(name: &str) -> PathBuf { Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/mini").join(name) }
fn expected(name: &str) -> Vec<u8> { std::fs::read(mini("expected").join(name)).unwrap_or_else(|e| panic!("expected/{name}: {e}")) }

/// Small chunks in the parallel mode, so that the fixtures exercise chunk boundaries (the knob must not
/// change any output).
fn init() {
    static ONCE: std::sync::Once = std::sync::Once::new();
    // SAFETY: set once, before any traversal of this test binary reads the environment
    ONCE.call_once(|| unsafe { std::env::set_var("M2_ACTIVE_MIN_CHUNK_READS", "40") });
}

fn tmp_dir(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("m2-active-test-{}-{}", std::process::id(), tag));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

struct Run { regions: Vec<AssemblyRegion>, stats: TraversalStats, igv: Vec<u8>, f1r2: Option<BTreeMap<String, Vec<u8>>>, parallel: bool }

fn run_with(bams: &[PathBuf], reference: &Path, normals: &[&str], intervals: &[Loc], params: Params, resources: Option<Box<dyn LocusResources>>) -> m2_active::Result<Run> {
    init();
    let normals: Vec<String> = normals.iter().map(|s| s.to_string()).collect();
    let collect = params.f1r2.is_some();
    let mut t = Traversal::new(bams, reference, intervals, &normals, params)?;
    t.set_locus_resources(resources);
    let mut regions = Vec::new();
    let mut igv = Vec::new();
    write_igv_header(&mut igv).unwrap();
    for r in &mut t {
        let r = r?;
        write_igv_region(&mut igv, "mini", &r.loc, r.is_active).unwrap();
        regions.push(r);
    }
    let f1r2 = if collect {
        let out = tmp_dir(&format!("f1r2-{:p}", &regions)).join("out.tar.gz");
        t.write_f1r2(&out)?;
        let members = untar_gz(&out);
        let _ = std::fs::remove_dir_all(out.parent().unwrap());
        Some(members)
    } else { None };
    Ok(Run { regions, stats: t.stats(), igv, f1r2, parallel: t.is_parallel() })
}

fn untar_gz(path: &Path) -> BTreeMap<String, Vec<u8>> {
    let mut tar = Vec::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path).unwrap()).read_to_end(&mut tar).unwrap();
    let mut out = BTreeMap::new();
    let mut order = Vec::new();
    let mut i = 0;
    while i + 512 <= tar.len() && tar[i] != 0 {
        let h = &tar[i..i + 512];
        let name = String::from_utf8(h[..100].iter().take_while(|&&b| b != 0).copied().collect()).unwrap();
        let size = usize::from_str_radix(std::str::from_utf8(&h[124..135]).unwrap().trim(), 8).unwrap();
        out.insert(name.clone(), tar[i + 512..i + 512 + size].to_vec());
        order.push(name);
        i += 512 + size.div_ceil(512) * 512;
    }
    // members are written sorted by name, per sample
    let mut sorted = order.clone();
    sorted.sort();
    assert_eq!(order, sorted);
    out
}

fn same_reads(a: &AssemblyRegion, b: &AssemblyRegion) -> bool {
    a.loc == b.loc && a.padded_loc == b.padded_loc && a.is_active == b.is_active && a.reads.len() == b.reads.len()
        && a.reads.iter().zip(&b.reads).all(|(x, y)| x.id == y.id && x.name == y.name && x.flags == y.flags && x.start == y.start && x.mapq == y.mapq && x.cigar == y.cigar
            && x.bases == y.bases && x.quals == y.quals && x.mate_tid == y.mate_tid && x.mate_start == y.mate_start && x.tlen == y.tlen && x.sample == y.sample && x.read_group == y.read_group)
}

fn assert_same(a: &Run, b: &Run, what: &str) {
    assert_eq!(a.regions.len(), b.regions.len(), "{what}: number of regions");
    for (x, y) in a.regions.iter().zip(&b.regions) { assert!(same_reads(x, y), "{what}: region {} differs", x.loc); }
    assert_eq!(a.stats.callable_sites, b.stats.callable_sites, "{what}: callable");
    assert_eq!(a.stats.filter_counts.summary(), b.stats.filter_counts.summary(), "{what}: filter counts");
    assert_eq!(a.f1r2, b.f1r2, "{what}: F1R2 members");
}

fn params(threads: usize) -> Params { Params { threads, inactive_region_reads: true, ..Params::default() } }
fn tn_bams() -> Vec<PathBuf> { vec![mini("tumor.bam"), mini("normal.bam")] }

/// `callable` of a GATK `.stats` file
fn gatk_callable(name: &str) -> u64 {
    let text = String::from_utf8(expected(name)).unwrap();
    text.lines().find_map(|l| l.strip_prefix("callable\t")).unwrap().trim().parse::<f64>().unwrap() as u64
}

/// histogram file with its columns sorted by label (GATK's column order in `.alt_histogram` varies from run to run)
fn sort_columns(file: &[u8]) -> String {
    let text = std::str::from_utf8(file).unwrap();
    let lines: Vec<&str> = text.split('\n').collect();
    let h = lines.iter().position(|l| l.starts_with("depth\t")).unwrap();
    let header: Vec<&str> = lines[h].split('\t').collect();
    let mut order: Vec<usize> = (1..header.len()).collect();
    order.sort_by_key(|&i| header[i]);
    let mut out = lines[..h].join("\n");
    for l in &lines[h..] {
        let f: Vec<&str> = l.split('\t').collect();
        out.push('\n');
        if f.len() == header.len() { out.push_str(f[0]); for &i in &order { out.push('\t'); out.push_str(f[i]); } } else { out.push_str(l); }
    }
    out
}

fn assert_f1r2_matches_gatk(run: &Run, gatk_prefix: &str, samples: &[&str]) {
    let got = run.f1r2.as_ref().unwrap();
    assert_eq!(got.len(), 3 * samples.len());
    for s in samples {
        for ext in ["alt_table", "ref_histogram"] {
            assert!(got[&format!("./{s}.{ext}")] == expected(&format!("{gatk_prefix}.{s}.{ext}")), "{gatk_prefix}: {s}.{ext} differs from GATK");
        }
        assert_eq!(sort_columns(&got[&format!("./{s}.alt_histogram")]), sort_columns(&expected(&format!("{gatk_prefix}.{s}.alt_histogram"))), "{gatk_prefix}: {s}.alt_histogram");
    }
}

#[test]
fn regions_match_gatk_serial_and_parallel() {
    let reference = mini("mini.fa");
    let serial = run_with(&tn_bams(), &reference, &[NORMAL], &[], params(1), None).unwrap();
    assert!(!serial.parallel);
    assert!(serial.igv == expected("mini_tn.igv"), "regions differ from GATK's --assembly-region-out");
    assert_eq!(serial.stats.callable_sites, gatk_callable("mini_tn.vcf.stats"));
    assert!(serial.regions.iter().any(|r| r.is_active));
    for threads in [2, 4] {
        let par = run_with(&tn_bams(), &reference, &[NORMAL], &[], params(threads), None).unwrap();
        assert!(par.parallel);
        assert_same(&serial, &par, "parallel vs serial");
    }
}

#[test]
fn cram_and_compressed_reference_match_bam() {
    let bam = run_with(&tn_bams(), &mini("mini.fa"), &[NORMAL], &[], params(1), None).unwrap();
    // CRAM 3.0 with tumor.cram.crai, CRAM 3.1 (bzip2 / lzma / rANS-Nx16 blocks) with normal.v31.crai, bgzip-compressed reference
    let crams = vec![mini("tumor.cram"), mini("normal.v31.cram")];
    for threads in [1, 3] {
        for reference in ["mini.fa", "mini.fa.gz"] {
            let cram = run_with(&crams, &mini(reference), &[NORMAL], &[], params(threads), None).unwrap();
            assert_same(&bam, &cram, &format!("CRAM, {reference}, {threads} threads"));
        }
        // BAM and CRAM mixed; normal.bam is indexed as normal.bai
        let mixed = run_with(&[mini("tumor.cram"), mini("normal.bam")], &mini("mini.fa.gz"), &[NORMAL], &[], params(threads), None).unwrap();
        assert_same(&bam, &mixed, "BAM + CRAM");
    }
    // interval lists: CRAM queries are coalesced and filtered, the reads must be those of the BAM queries
    let ivs = [Loc::new(0, 1500, 1600), Loc::new(0, 1900, 2100), Loc::new(0, 2400, 2400), Loc::new(0, 7000, 8200), Loc::new(0, 11000, 12000)];
    let bam = run_with(&tn_bams(), &mini("mini.fa"), &[NORMAL], &ivs, params(1), None).unwrap();
    for threads in [1, 3] {
        let cram = run_with(&crams, &mini("mini.fa.gz"), &[NORMAL], &ivs, params(threads), None).unwrap();
        assert_same(&bam, &cram, "CRAM with intervals");
    }
}

#[test]
fn f1r2_matches_gatk() {
    let with = |threads: usize, f: F1r2Params| Params { f1r2: Some(f), ..params(threads) };
    let tumor = "synthetic.challenge.set4.tumour";
    let serial = run_with(&tn_bams(), &mini("mini.fa"), &[NORMAL], &[], with(1, F1r2Params::default()), None).unwrap();
    assert_f1r2_matches_gatk(&serial, "mini_tn", &[tumor]);
    assert!(serial.igv == expected("mini_tn.igv"));
    for threads in [2, 4] {
        let par = run_with(&tn_bams(), &mini("mini.fa"), &[NORMAL], &[], with(threads, F1r2Params::default()), None).unwrap();
        assert!(par.parallel);
        assert_same(&serial, &par, "F1R2 parallel vs serial");
    }
    // CRAM input gives the same counts
    let cram = run_with(&[mini("tumor.cram"), mini("normal.v31.cram")], &mini("mini.fa.gz"), &[NORMAL], &[], with(3, F1r2Params::default()), None).unwrap();
    assert_same(&serial, &cram, "F1R2 from CRAM");
    // non-default arguments, tumor-only
    let opts = F1r2Params { min_median_map_qual: 40, min_base_quality: 25, max_depth: 30 };
    for threads in [1, 3] {
        let run = run_with(&[mini("tumor.bam")], &mini("mini.fa"), &[], &[], with(threads, opts.clone()), None).unwrap();
        assert_f1r2_matches_gatk(&run, "mini_to_opts", &[tumor]);
    }
    // not collected unless asked for
    let mut t = Traversal::new(&tn_bams(), mini("mini.fa"), &[], &[NORMAL.to_string()], params(1)).unwrap();
    assert!(t.write_f1r2(std::env::temp_dir().join("never-written.tar.gz")).is_err());
    assert!(Traversal::new(&tn_bams(), mini("mini.fa"), &[], &[], with(1, F1r2Params { max_depth: 0, ..F1r2Params::default() })).is_err());
}

#[test]
fn forced_active_sites_match_gatk() {
    let dict = Traversal::new(&tn_bams(), mini("mini.fa"), &[], &[], params(1)).unwrap().header().seq_dict.clone();
    let sites = |fcf: bool| -> Option<Box<dyn LocusResources>> { Some(Box::new(ForcedSites::from_vcf(mini("alleles.vcf"), &dict, fcf).unwrap())) };
    let plain = ForcedSites::from_vcf(mini("alleles.vcf"), &dict, false).unwrap();
    assert!(plain.contains(0, 5005) && !plain.contains(0, 5006) && !plain.contains(0, 3500));
    assert!(ForcedSites::from_vcf(mini("alleles.vcf"), &dict, true).unwrap().contains(0, 3500));
    for (fcf, name) in [(false, "mini_alleles"), (true, "mini_alleles_fcf")] {
        let serial = run_with(&tn_bams(), &mini("mini.fa"), &[NORMAL], &[], params(1), sites(fcf)).unwrap();
        assert!(serial.igv == expected(&format!("{name}.igv")), "{name}: regions differ from GATK");
        assert_eq!(serial.stats.callable_sites, gatk_callable(&format!("{name}.vcf.stats")), "{name}: callable");
        for threads in [2, 4] {
            let par = run_with(&tn_bams(), &mini("mini.fa"), &[NORMAL], &[], params(threads), sites(fcf)).unwrap();
            assert!(par.parallel);
            assert_same(&serial, &par, name);
        }
    }
    // tumor-only with intervals that start, end and lie in read-free stretches
    let ivs = [Loc::new(0, 1, 2000), Loc::new(0, 2900, 3100), Loc::new(0, 4990, 5002), Loc::new(0, 8000, 12000)];
    let serial = run_with(&[mini("tumor.bam")], &mini("mini.fa"), &[], &ivs, params(1), sites(false)).unwrap();
    assert!(serial.igv == expected("mini_alleles_to_L.igv"), "regions with intervals differ from GATK");
    assert_eq!(serial.stats.callable_sites, gatk_callable("mini_alleles_to_L.vcf.stats"));
    let par = run_with(&[mini("tumor.bam")], &mini("mini.fa"), &[], &ivs, params(3), sites(false)).unwrap();
    assert_same(&serial, &par, "forced sites with intervals");
    // forced loci change the regions (the hook is not a no-op)
    let without = run_with(&tn_bams(), &mini("mini.fa"), &[NORMAL], &[], params(1), None).unwrap();
    assert!(without.igv != expected("mini_alleles.igv"));
}

#[test]
fn force_active_flag_matches_gatk() {
    for threads in [1, 3] {
        let run = run_with(&tn_bams(), &mini("mini.fa"), &[NORMAL], &[], Params { force_active: true, ..params(threads) }, None).unwrap();
        assert!(run.igv == expected("mini_forceactive.igv"));
        assert!(run.regions.iter().all(|r| r.is_active));
    }
}

fn err_of(bams: &[PathBuf], reference: &Path, normals: &[&str], threads: usize) -> String {
    match run_with(bams, reference, normals, &[], params(threads), None) { Ok(_) => panic!("expected an error"), Err(e) => e.to_string() }
}

#[test]
fn missing_files_and_indexes_are_reported() {
    let d = tmp_dir("missing");
    // no index
    std::fs::copy(mini("tumor.bam"), d.join("t.bam")).unwrap();
    let e = err_of(&[d.join("t.bam")], &mini("mini.fa"), &[], 1);
    assert!(e.contains("no index found") && e.contains("t.bam.bai") && e.contains("coordinate-sorted"), "{e}");
    std::fs::copy(mini("tumor.cram"), d.join("t.cram")).unwrap();
    assert!(err_of(&[d.join("t.cram")], &mini("mini.fa"), &[], 1).contains("no index found"));
    // no such file
    let e = err_of(&[d.join("nope.bam")], &mini("mini.fa"), &[], 1);
    assert!(e.contains("nope.bam") && e.contains("does not exist"), "{e}");
    // reference without .fai / compressed reference without .gzi / missing reference
    std::fs::copy(mini("mini.fa"), d.join("r.fa")).unwrap();
    let e = err_of(&tn_bams(), &d.join("r.fa"), &[], 1);
    assert!(e.contains("r.fa.fai") && e.contains("samtools faidx"), "{e}");
    std::fs::copy(mini("mini.fa.gz"), d.join("r.fa.gz")).unwrap();
    std::fs::copy(mini("mini.fa.gz.fai"), d.join("r.fa.gz.fai")).unwrap();
    let e = err_of(&tn_bams(), &d.join("r.fa.gz"), &[], 1);
    assert!(e.contains("r.fa.gz.gzi") && e.contains("bgzip"), "{e}");
    assert!(err_of(&tn_bams(), &d.join("missing.fa"), &[], 1).contains("does not exist"));
    let _ = std::fs::remove_dir_all(d);
}

#[test]
fn reference_dictionary_mismatch_is_reported() {
    let d = tmp_dir("dict");
    // same contig name, different length
    let seq = "ACGT".repeat(250);
    std::fs::write(d.join("short.fa"), format!(">mini\n{seq}\n")).unwrap();
    std::fs::write(d.join("short.fa.fai"), "mini\t1000\t6\t1000\t1001\n").unwrap();
    let e = err_of(&tn_bams(), &d.join("short.fa"), &[], 1);
    assert!(e.contains("incompatible contigs") && e.contains("12000") && e.contains("1000"), "{e}");
    // no contig in common
    std::fs::write(d.join("other.fa"), format!(">chrZ\n{seq}\n")).unwrap();
    std::fs::write(d.join("other.fa.fai"), "chrZ\t1000\t6\t1000\t1001\n").unwrap();
    let e = err_of(&tn_bams(), &d.join("other.fa"), &[], 1);
    assert!(e.contains("no overlapping contigs"), "{e}");
    let _ = std::fs::remove_dir_all(d);
}

#[test]
fn unsorted_input_is_reported() {
    // unsorted.bam has two neighbouring records swapped under an index that is valid for its byte layout
    for threads in [1, 3] {
        let e = err_of(&[mini("unsorted.bam")], &mini("mini.fa"), &[], threads);
        assert!(e.contains("not coordinate-sorted") && e.contains("unsorted.bam"), "{threads} threads: {e}");
    }
}

#[test]
fn absent_normal_sample_is_reported() {
    let e = err_of(&tn_bams(), &mini("mini.fa"), &["nosuchsample"], 1);
    assert!(e.contains("nosuchsample") && e.contains("is not in BAM header") && e.contains(NORMAL), "{e}");
}

#[test]
fn reads_without_read_group() {
    // no @RG line at all: nothing can be attributed to a sample
    let e = err_of(&[mini("no_rg.bam")], &mini("mini.fa"), &[], 1);
    assert!(e.contains("@RG") && e.contains("SM"), "{e}");
    // every third read lacks the RG tag: GATK drops those reads (WellformedReadFilter) and carries on
    let serial = run_with(&[mini("some_reads_without_rg.bam")], &mini("mini.fa"), &[], &[], params(1), None).unwrap();
    assert!(serial.igv == expected("mini_somerg.igv"), "regions differ from GATK");
    assert_eq!(serial.stats.callable_sites, gatk_callable("mini_somerg.vcf.stats"));
    let wellformed = m2_active::filters::FILTER_NAMES.iter().position(|n| n.contains("Wellformed")).unwrap();
    assert_eq!(serial.stats.filter_counts.filtered[wellformed], 67);
    let par = run_with(&[mini("some_reads_without_rg.bam")], &mini("mini.fa"), &[], &[], params(3), None).unwrap();
    assert_same(&serial, &par, "reads without RG");
}

//! End-to-end comparison with outputs of the real GATK 4.6.1.0 `FilterMutectCalls`.
//!
//! Each fixture in tests/data/golden is: `<name>.unfiltered.vcf.gz` (GATK Mutect2 output),
//! `<name>.stats`, `<name>.args` (extra tool arguments, one per line; `@D@` = fixture directory),
//! `<name>.expected.vcf.gz` and `<name>.expected.filteringStats.tsv` (GATK FilterMutectCalls output).
//! The `##GATKCommandLine` header lines were removed from the VCFs (they hold local paths).

use m2_filter::engine::{run_filter_mutect_calls, FilterArgs, RefSource, Strategy};
use std::io::Read;
use std::path::{Path, PathBuf};

fn golden_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/golden")
}

fn read_text(p: &Path) -> String {
    let mut raw = Vec::new();
    std::fs::File::open(p).unwrap_or_else(|e| panic!("{}: {e}", p.display())).read_to_end(&mut raw).unwrap();
    if raw.starts_with(&[0x1f, 0x8b]) {
        let mut s = String::new();
        flate2::read::MultiGzDecoder::new(&raw[..]).read_to_string(&mut s).unwrap();
        s
    } else {
        String::from_utf8(raw).unwrap()
    }
}

/// A reference that serves the bases stored in `<name>.refbases` (`contig<TAB>length` header lines, then
/// `contig<TAB>start<TAB>bases` windows), enough for the read-orientation filter of a fixture.
struct WindowRef {
    lens: Vec<(String, i64)>,
    windows: Vec<(String, i64, Vec<u8>)>,
}

impl RefSource for WindowRef {
    fn fetch(&mut self, contig: &str, start: i64, end: i64) -> Option<Vec<u8>> {
        let w = self.windows.iter().find(|(c, s, b)| c == contig && *s <= start && end < *s + b.len() as i64)?;
        Some(w.2[(start - w.1) as usize..=(end - w.1) as usize].to_vec())
    }

    fn contig_len(&self, contig: &str) -> Option<i64> {
        self.lens.iter().find(|(c, _)| c == contig).map(|(_, l)| *l)
    }
}

fn parse_args(name: &str) -> FilterArgs {
    let dir = golden_dir();
    let text = read_text(&dir.join(format!("{name}.args")));
    let words: Vec<String> = text.lines().filter(|l| !l.is_empty()).map(|l| l.replace("@D@", &dir.display().to_string())).collect();
    let mut a = FilterArgs::default();
    let mut it = words.into_iter();
    while let Some(k) = it.next() {
        let mut v = || it.next().unwrap();
        match k.as_str() {
            "--threshold-strategy" => {
                a.threshold_strategy = match v().as_str() {
                    "CONSTANT" => Strategy::Constant,
                    "FALSE_DISCOVERY_RATE" => Strategy::FalseDiscoveryRate,
                    _ => Strategy::OptimalFScore,
                }
            }
            "--f-score-beta" => a.f_score_beta = v().parse().unwrap(),
            "--false-discovery-rate" => a.max_false_discovery_rate = v().parse().unwrap(),
            "--initial-threshold" => a.initial_posterior_threshold = v().parse().unwrap(),
            "--contamination-estimate" => a.contamination_estimate = v().parse().unwrap(),
            "--min-median-base-quality" => a.min_median_base_quality = v().parse().unwrap(),
            "--min-median-mapping-quality" => a.min_median_mapping_quality = v().parse().unwrap(),
            "--min-median-read-position" => a.min_median_read_position = v().parse().unwrap(),
            "--max-median-fragment-length-difference" => a.max_median_fragment_length_difference = v().parse().unwrap(),
            "--unique-alt-read-count" => a.unique_alt_read_count = v().parse().unwrap(),
            "--min-reads-per-strand" => a.min_reads_on_each_strand = v().parse().unwrap(),
            "--min-allele-fraction" => a.min_af = v().parse().unwrap(),
            "--max-n-ratio" => a.n_ratio = v().parse().unwrap(),
            "--long-indel-length" => a.long_indel_length = v().parse().unwrap(),
            "--max-events-in-region" => a.max_events_in_region = v().parse().unwrap(),
            "--mitochondria-mode" => a.mitochondria = true,
            "--microbial-mode" => a.microbial = true,
            "--contamination-table" => a.contamination_tables.push(PathBuf::from(v())),
            "--tumor-segmentation" => a.tumor_segmentation_tables.push(PathBuf::from(v())),
            "--orientation-bias-artifact-priors" => a.read_orientation_prior_tar_gzs.push(PathBuf::from(v())),
            o => panic!("fixture {name}: unsupported argument {o}"),
        }
    }
    a
}

fn run_fixture(name: &str) {
    let dir = golden_dir();
    let out = std::env::temp_dir().join(format!("m2_filter_golden_{}_{name}", std::process::id()));
    std::fs::create_dir_all(&out).unwrap();
    let args = parse_args(name);
    let input = m2_filter::vcf::read_vcf(&dir.join(format!("{name}.unfiltered.vcf.gz"))).unwrap();
    let callable = m2_filter::tables::read_callable_sites(&dir.join(format!("{name}.stats"))).unwrap();
    let ref_path = dir.join(format!("{name}.refbases"));
    let mut reference = if ref_path.exists() {
        let mut r = WindowRef { lens: Vec::new(), windows: Vec::new() };
        for l in read_text(&ref_path).lines() {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() == 2 {
                r.lens.push((f[0].to_string(), f[1].parse().unwrap()));
            } else {
                r.windows.push((f[0].to_string(), f[1].parse().unwrap(), f[2].as_bytes().to_vec()));
            }
        }
        Some(r)
    } else {
        None
    };
    let (out_vcf, out_stats) = (out.join("out.vcf"), out.join("out.filteringStats.tsv"));
    run_filter_mutect_calls(&input, &args, callable, reference.as_mut().map(|r| r as &mut dyn RefSource), &[], &out_vcf, &out_stats).unwrap();

    let expected = read_text(&dir.join(format!("{name}.expected.vcf.gz")));
    let got = read_text(&out_vcf);
    let exact = m2_filter::jintrinsics::JVM_EXACT_INTRINSICS;
    let (e, g): (Vec<&str>, Vec<&str>) = (expected.lines().collect(), got.lines().collect());
    assert_eq!(e.len(), g.len(), "{name}: number of lines");
    let mut n_records = 0;
    for (i, (el, gl)) in e.iter().zip(&g).enumerate() {
        if exact || el.starts_with('#') {
            assert_eq!(el, gl, "{name}: line {}", i + 1);
        } else {
            // without the JVM-identical libm, phred-scaled annotations could in principle round differently
            assert_eq!(el.split('\t').nth(6), gl.split('\t').nth(6), "{name}: FILTER of line {}", i + 1);
        }
        n_records += !el.starts_with('#') as usize;
    }
    assert!(n_records > 50, "{name}: fixture too small");
    if exact {
        assert_eq!(read_text(&dir.join(format!("{name}.expected.filteringStats.tsv"))), read_text(&out_stats), "{name}: filtering stats");
    }
    std::fs::remove_dir_all(&out).ok();
}

#[test]
fn tumor_normal_defaults() {
    run_fixture("tn_1");
}

#[test]
fn germline_resource_with_contamination_estimate_and_f_beta() {
    run_fixture("hcc_germline_contest");
}

#[test]
fn hard_filter_thresholds() {
    run_fixture("tn_3_hard");
}

#[test]
fn tumor_only_false_discovery_rate_microbial() {
    run_fixture("to_1_fdr_microbial");
}

#[test]
fn orientation_priors_contamination_table_and_segmentation() {
    run_fixture("hcc_ori_contam");
}

#[test]
fn mitochondria_mode() {
    run_fixture("mito_wgs");
}

/// GATK Mutect2 `-ERC GVCF` output: reference blocks and `<NON_REF>` symbolic alleles.
#[test]
fn gvcf_with_symbolic_alleles() {
    run_fixture("gvcf_to1");
}

/// A real Mutect2 VCF with `PON`, `NCount` and `AS_UNIQ_ALT_READ_COUNT` annotations added by hand (Mutect2
/// does not emit them by default) so that the panel-of-normals, N-ratio and duplicate filters fire.
#[test]
fn panel_of_normals_duplicate_and_n_ratio_filters() {
    run_fixture("synth_pon_dup_nratio");
}

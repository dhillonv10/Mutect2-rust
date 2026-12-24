//! `LearnReadOrientationModel` against the real GATK 4.6.1.0 tool: tests/data/learn/hcc.f1r2.tar.gz is the
//! `--f1r2-tar-gz` output of GATK Mutect2, hcc.expected.orientation_priors the table GATK learned from it.

use m2_filter::learn::{learn_read_orientation_model, run_learn_read_orientation_model, LearnParams};
use std::path::Path;

fn data(name: &str) -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/learn").join(name)
}

#[test]
fn priors_table_matches_gatk() {
    let input = m2_filter::tar::read_tar_gz(&data("hcc.f1r2.tar.gz")).unwrap();
    let (collections, log) = learn_read_orientation_model(&[input], &LearnParams::default()).unwrap();
    assert_eq!(collections.len(), 1);
    assert_eq!(collections[0].sample, "HCC1143");
    assert_eq!(log.len(), 32, "one log line per canonical 3-mer");
    let expected = std::fs::read_to_string(data("hcc.expected.orientation_priors")).unwrap();
    let got = collections[0].to_table_text();
    if m2_filter::jintrinsics::JVM_EXACT_INTRINSICS {
        assert_eq!(expected, got);
    } else {
        // same rows and row order; values within rounding of a different libm
        let (e, g): (Vec<&str>, Vec<&str>) = (expected.lines().collect(), got.lines().collect());
        assert_eq!(e.len(), g.len());
        for (el, gl) in e.iter().zip(&g).skip(2) {
            let (ef, gf): (Vec<&str>, Vec<&str>) = (el.split('\t').collect(), gl.split('\t').collect());
            assert_eq!(ef[..2], gf[..2]);
            assert_eq!(ef[14..], gf[14..]);
            for i in 2..14 {
                let (a, b): (f64, f64) = (ef[i].parse().unwrap(), gf[i].parse().unwrap());
                assert!((a - b).abs() <= 1e-9 * a.abs().max(1e-300), "{el} vs {gl}");
            }
        }
    }
}

#[test]
fn tar_round_trip_and_tool_output() {
    let out = std::env::temp_dir().join(format!("m2_filter_learn_{}.tar.gz", std::process::id()));
    run_learn_read_orientation_model(&[data("hcc.f1r2.tar.gz")], &out, &LearnParams::default()).unwrap();
    let files = m2_filter::tar::read_tar_gz(&out).unwrap();
    std::fs::remove_file(&out).ok();
    assert_eq!(files.len(), 1);
    assert_eq!(files[0].0, "./HCC1143.orientation_priors"); // IOUtils.writeTarGz member naming
    // what FilterMutectCalls reads back is what was learned
    let c = m2_filter::orientation::ArtifactPriorCollection::parse(&String::from_utf8_lossy(&files[0].1), "t").unwrap();
    assert_eq!(c.to_table_text().into_bytes(), files[0].1);
    assert!(run_learn_read_orientation_model(&[data("hcc.f1r2.tar.gz")], Path::new("x.tgz"), &LearnParams::default()).is_err());
}

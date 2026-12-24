//! `VcfSites::open_within` (records near the traversal intervals only, through the tabix index when there is
//! one) must answer every query inside the windows like the fully loaded file.

use m2_core::types::SeqDict;
use m2_genotype::params::{GermlineResource, PanelOfNormals};
use m2_genotype::VcfSites;
use std::io::Read;

#[test]
fn windowed_loading_equals_full_loading_inside_the_windows() {
    let gz = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../mutect2-rs/tests/data/realism/resource_tabix_windows/res.vcf.gz");
    let dict = SeqDict { names: vec!["20".to_string(), "21".to_string()], lengths: vec![10000, 7000] };
    let full = VcfSites::open(&gz, &dict).unwrap();
    assert!(full.len() > 900);
    // the same records as plain text (no index: streamed and filtered)
    let dir = std::env::temp_dir().join(format!("m2_resource_windows_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let plain = dir.join("res.vcf");
    let mut text = Vec::new();
    rust_htslib::bgzf::Reader::from_path(&gz).unwrap().read_to_end(&mut text).unwrap();
    std::fs::write(&plain, &text).unwrap();

    let windows = [(0, 2000, 2600), (0, 2550, 2700), (0, 2701, 3000), (0, 9000, 9050), (1, 1, 40), (1, 6990, 7000), (0, 5000, 5000)];
    for path in [&gz, &plain] {
        let part = VcfSites::open_within(path, &dict, &windows).unwrap();
        assert!(part.len() < full.len() / 2 && !part.is_empty());
        let key = |s: &VcfSites, tid: i32, a: i64, b: i64| -> Vec<String> {
            s.records_overlapping(tid, a, b).map(|r| format!("{} {} {:?} {:?} {}", r.start, r.end, r.ref_allele, r.alt_alleles, r.filtered)).collect()
        };
        for &(tid, s, e) in &windows {
            assert_eq!(key(&part, tid, s, e), key(&full, tid, s, e));
            for pos in s..=e {
                assert_eq!(key(&part, tid, pos, pos), key(&full, tid, pos, pos), "overlap {tid}:{pos}");
                assert_eq!(format!("{:?}", part.variants_starting_at(tid, pos)), format!("{:?}", full.variants_starting_at(tid, pos)), "germline {tid}:{pos}");
                assert_eq!(part.has_site(tid, pos), full.has_site(tid, pos), "pon {tid}:{pos}");
            }
        }
    }
    std::fs::remove_dir_all(&dir).ok();
}

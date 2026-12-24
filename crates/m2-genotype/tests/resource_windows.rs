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
            s.records_overlapping(tid, a, b).iter().map(|r| format!("{} {} {:?} {:?} {}", r.start, r.end, r.ref_allele, r.alt_alleles, r.filtered)).collect()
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

/// A file read on demand (chunks through the tabix index, few of them kept) must answer every query like the
/// fully loaded file: the two genotyping-side queries, `records_overlapping`, `next_covered_locus`, and the three
/// active-region queries, in ascending, descending and scattered order.
#[test]
fn on_demand_reading_equals_full_loading() {
    use m2_active::LocusResources;
    use m2_genotype::resources::ActiveRegionResources;
    use std::sync::Arc;
    let gz = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../mutect2-rs/tests/data/realism/resource_tabix_windows/res.vcf.gz");
    let dict = SeqDict { names: vec!["20".to_string(), "21".to_string(), "22".to_string()], lengths: vec![10000, 7000, 500] };
    // loaded whole: the fixture is far below the size from which `open` reads on demand
    let full = Arc::new(VcfSites::open(&gz, &dict).unwrap());
    assert!(!full.is_on_demand() && full.len() > 900);
    let key = |s: &VcfSites, tid: i32, a: i64, b: i64| -> Vec<String> {
        s.records_overlapping(tid, a, b).iter().map(|r| format!("{} {} {:?} {:?} {}", r.start, r.end, r.ref_allele, r.alt_alleles, r.filtered)).collect()
    };
    let active = |sites: &Arc<VcfSites>, fcf: bool| -> ActiveRegionResources {
        let mut a = ActiveRegionResources::default();
        a.germline_resource = Some(sites.clone());
        a.panel_of_normals = Some(sites.clone());
        a.given_alleles = Some(sites.clone());
        a.force_call_filtered = fcf;
        a
    };
    let mut n_overlap = 0;
    for (chunk_bp, capacity) in [(37, 2), (500, 1), (1000, 3), (1 << 18, 32)] {
        let lazy = Arc::new(VcfSites::open_on_demand(&gz, &dict, Some(chunk_bp), Some(capacity)).unwrap());
        assert!(lazy.is_on_demand());
        // scattered single loci and ranges crossing several chunks
        let mut x = 12345u64;
        let mut rnd = |n: i64| -> i64 { x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ((x >> 33) as i64).rem_euclid(n) };
        for _ in 0..600 {
            let tid = rnd(3) as i32;
            let len = dict.lengths[tid as usize];
            let (a, w) = (rnd(len + 40) - 20, rnd(4 * chunk_bp.min(3000)));
            assert_eq!(key(&lazy, tid, a, a + w), key(&full, tid, a, a + w), "range {tid}:{a}+{w} chunk {chunk_bp}");
            assert_eq!(format!("{:?}", lazy.variants_starting_at(tid, a)), format!("{:?}", full.variants_starting_at(tid, a)));
            assert_eq!(lazy.has_site(tid, a), full.has_site(tid, a));
            for fcf in [false, true] {
                let accept = |r: &m2_genotype::resources::SiteRecord| fcf || !r.filtered;
                assert_eq!(lazy.next_covered_locus(tid, a, accept), full.next_covered_locus(tid, a, accept), "next {tid}:{a} fcf {fcf} chunk {chunk_bp}");
            }
        }
        // the active-region side, as a traversal uses it (its own clone, mostly ascending loci)
        for fcf in [false, true] {
            let (mut l, mut f) = (active(&lazy, fcf), active(&full, fcf));
            for tid in 0..3 {
                let len = dict.lengths[tid as usize];
                let ascending: Vec<i64> = (0..=len + 3).collect();
                let descending: Vec<i64> = (0..=len + 3).rev().step_by(7).collect();
                for &pos in ascending.iter().chain(&descending) {
                    let (gl, gf) = (l.germline_alleles(tid, pos), f.germline_alleles(tid, pos));
                    assert_eq!(gl.len(), gf.len(), "germline {tid}:{pos}");
                    for (p, q) in gl.iter().zip(&gf) { assert_eq!((p.af.to_bits(), p.ref_len, p.alt_len, p.ref_first_base), (q.af.to_bits(), q.ref_len, q.alt_len, q.ref_first_base)); }
                    n_overlap += gl.len();
                    assert_eq!(l.in_pon(tid, pos), f.in_pon(tid, pos), "pon {tid}:{pos}");
                    assert_eq!(l.is_forced_active(tid, pos), f.is_forced_active(tid, pos), "forced {tid}:{pos}");
                    assert_eq!(l.next_forced_active(tid, pos), f.next_forced_active(tid, pos), "next forced {tid}:{pos} fcf {fcf} chunk {chunk_bp}");
                }
                // the walk of the traversal: from one forced locus to the next
                let (mut from, mut steps) = (1, 0);
                while let Some(p) = l.next_forced_active(tid, from) {
                    assert_eq!(f.next_forced_active(tid, from), Some(p));
                    from = p + 1;
                    steps += 1;
                }
                assert_eq!(f.next_forced_active(tid, from), None);
                assert!(tid == 2 || steps > 100, "{steps}");
            }
        }
        // no more chunks are kept than asked for
        assert!(lazy.len() < full.len() || chunk_bp > 10000);
    }
    assert!(n_overlap > 1000);
    assert!(VcfSites::open_on_demand(std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("Cargo.toml"), &dict, None, None).is_err());
}

/// An uncompressed VCF read on demand through its Tribble index (`.idx` written by GATK: a linear index and an
/// interval-tree index) must answer like the loaded file.
#[test]
fn tribble_indexed_reading_equals_full_loading() {
    let fixtures = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../m2-tools/tests/data/tribble");
    let dict = SeqDict { names: vec!["20".to_string(), "chrM".to_string()], lengths: vec![63025520, 16569] };
    let dir = std::env::temp_dir().join(format!("m2_resource_tribble_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut n_checked = 0;
    for (vcf, idx) in [("blocks.g.vcf", "blocks.g.vcf.idx"), ("blocks.g.vcf", "blocks.g.vcf.IndexFeatureFile.idx"), ("sparse.vcf", "sparse.vcf.idx"), ("chrM.vcf", "chrM.vcf.idx")] {
        let path = dir.join(vcf);
        std::fs::copy(fixtures.join(vcf), &path).unwrap();
        std::fs::copy(fixtures.join(idx), dir.join(format!("{vcf}.idx"))).unwrap();
        let full = VcfSites::open(&path, &dict).unwrap();
        assert!(!full.is_on_demand() && full.len() > 30);
        let key = |s: &VcfSites, tid: i32, a: i64, b: i64| -> Vec<String> {
            s.records_overlapping(tid, a, b).iter().map(|r| format!("{} {} {:?} {:?} {}", r.start, r.end, r.ref_allele, r.alt_alleles, r.filtered)).collect()
        };
        let tid = if vcf == "chrM.vcf" { 1 } else { 0 };
        let all = full.records_overlapping(tid, 1, dict.lengths[tid as usize]);
        let (lo, hi) = (all.iter().map(|r| r.start).min().unwrap(), all.iter().map(|r| r.end).max().unwrap());
        for (chunk_bp, capacity) in [(53, 2), (1000, 1), (1 << 18, 32)] {
            let lazy = VcfSites::open_on_demand(&path, &dict, Some(chunk_bp), Some(capacity)).unwrap();
            assert!(lazy.is_on_demand());
            assert_eq!(key(&lazy, tid, 1, dict.lengths[tid as usize]).len(), all.len(), "{vcf} {idx}: all records");
            let mut x = 99u64;
            let mut rnd = |n: i64| -> i64 { x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ((x >> 33) as i64).rem_euclid(n) };
            for _ in 0..400 {
                let (a, w) = (lo - 50 + rnd(hi - lo + 100), rnd(300));
                assert_eq!(key(&lazy, tid, a, a + w), key(&full, tid, a, a + w), "{vcf} {idx}: range {a}+{w} chunk {chunk_bp}");
                assert_eq!(format!("{:?}", lazy.variants_starting_at(tid, a)), format!("{:?}", full.variants_starting_at(tid, a)));
                assert_eq!(lazy.has_site(tid, a), full.has_site(tid, a));
                let accept = |r: &m2_genotype::resources::SiteRecord| !r.filtered;
                assert_eq!(lazy.next_covered_locus(tid, a, accept), full.next_covered_locus(tid, a, accept), "{vcf} {idx}: next {a} chunk {chunk_bp}");
                n_checked += 1;
            }
            // every record start, and the loci around it
            for r in all.iter() {
                for pos in [r.start - 1, r.start, r.end, r.end + 1] {
                    assert_eq!(key(&lazy, tid, pos, pos), key(&full, tid, pos, pos), "{vcf} {idx}: locus {pos} chunk {chunk_bp}");
                }
            }
            // the other contig has no records
            assert!(key(&lazy, 1 - tid, 1, 16000).is_empty());
        }
    }
    assert!(n_checked == 4 * 3 * 400);
    std::fs::remove_dir_all(&dir).ok();
}

//! Hand-picked tricky cases; every expected value was printed by the real GATK 4.6.1.0 classes
//! (see NOTES.md, "Testing"). The broad coverage is in `differential.rs`.

use m2_core::alignment::*;
use m2_core::cigar::*;
use m2_core::clipping::*;
use m2_core::haplotype::*;
use m2_core::read_utils::*;
use m2_core::*;

fn cg(s: &str) -> Cigar { cigar_from_str(s) }
fn res(r: CigarBuilderResult) -> String { format!("{} {} {}", cigar_to_string(&r.cigar), r.leading_deletion_bases_removed, r.trailing_deletion_bases_removed) }
fn q(s: &str) -> Vec<u8> { s.bytes().map(|b| b - 33).collect() }

#[test]
fn cigar_builder() {
    assert_eq!(res(CigarBuilder::default().add_all(&cg("3S2D10I7D10M")).make_and_record_deletions_removed_result()), "3S10I10M 9 0");
    assert_eq!(res(CigarBuilder::default().add_all(&cg("10M1I10D5M3D2I4S")).make_and_record_deletions_removed_result()), "10M10D1I5M2I4S 0 3");
    assert_eq!(res(CigarBuilder::new(false).add_all(&cg("2D5M5M0I3D")).make_and_record_deletions_removed_result()), "2D10M3D 0 0");
    // trailing deletion removed in make(), then more elements, then make() again
    let mut b = CigarBuilder::default();
    b.add_all(&cg("3M3D"));
    assert_eq!(cigar_to_string(&b.make()), "3M");
    assert_eq!(b.trailing_deletion_bases_removed(), 3);
    // errors
    assert!(CigarBuilder::default().add_all(&cg("5S")).try_make(false).is_err());
    assert!(CigarBuilder::default().add_all(&cg("5M2S3M")).try_make(false).is_err());
    assert!(CigarBuilder::default().add_all(&cg("5D")).try_make(false).is_err());
    assert_eq!(CigarBuilder::default().add_all(&cg("5D")).try_make(true), Ok(vec![]));
}

#[test]
fn left_align_and_friends() {
    assert_eq!(res(left_align_indels(&cg("2S2M2I"), b"GGAA", b"TTAAAA", 2)), "2S2I2M 0 0");
    assert_eq!(res(left_align_indels(&cg("7M2D4M"), b"GTATATATATGCC", b"GTATATATGCC", 0)), "1M2D10M 0 0");
    assert_eq!(res(left_align_indels(&cg("3M2I3M1D3M"), b"ACACGTTTAC", b"ACACACGTTAC", 0)), "2I5M1D4M 0 0");
    assert_eq!(get_bases_covering_ref_interval(0, 3, b"ACTTGT", 0, &cg("2I4M")).unwrap(), b"TTGT");
    assert_eq!(cigar_to_string(&apply_cigar_to_cigar(&cg("1M2D3M"), &cg("2M1I3M"))), "1M1D3M");
    assert_eq!(cigar_to_string(&apply_cigar_to_cigar(&cg("3M1I2M"), &cg("2M1D3M"))), "2M1D1M1I2M");
    assert_eq!(cigar_to_string(&apply_cigar_to_cigar(&cg("1M1I3M"), &cg("5M"))), "1M1I3M");
    assert_eq!(cigar_to_string(&apply_cigar_to_cigar(&cg("3M"), &cg("2M3D1M"))), "2M3D1M");
    assert_eq!(res(trim_cigar_by_reference(&cg("10M2D5M3I10M"), 10, 18)), "5M3I2M 2 0");
    assert_eq!(res(trim_cigar_by_bases(&cg("10M2D5M3I10M"), 15, 17)), "3I 0 0");
    assert_eq!(get_read_index_for_reference_coordinate(100, &cg("5M3D5M"), 106), (5, Some(CigarOp::D)));
    assert_eq!(get_read_index_for_reference_coordinate(100, &cg("5M3D5M"), 110), (7, Some(CigarOp::M)));
    assert_eq!(get_read_index_for_reference_coordinate(100, &cg("5M3D5M"), 113), (READ_INDEX_NOT_FOUND, None));
}

fn test_read(start: i64) -> Read {
    Read {
        name: "x".into(), flags: 99, tid: 0, start, mapq: 60, cigar: cg("3S5M2D4M1I3M2S"), bases: b"AAACCCCCGGGGTTTTAA".to_vec(), quals: q("##!5555555555555!#"),
        mate_tid: 0, mate_start: 105, tlen: 12, sample: 0, read_group: 0, base_ins_quals: None, base_del_quals: Some(q("ABCDEFGHIJKLMNOPQR")), id: 1, _reserved: (),
    }
}
/// flags assignedStart getStart getEnd cigar bases quals mapq BI BD
fn rd(r: &Read) -> String {
    let f = |v: &Option<Vec<u8>>| v.as_ref().map(|v| v.iter().map(|b| (b + 33) as char).collect::<String>()).unwrap_or("null".into());
    format!("{} {} {} {} {} {} {} mq{} BI={} BD={}", r.flags, r.start, get_start(r), get_end(r), cigar_to_string(&r.cigar), String::from_utf8_lossy(&r.bases),
        r.quals.iter().map(|b| (b + 33) as char).collect::<String>(), r.mapq, f(&r.base_ins_quals), f(&r.base_del_quals))
}

#[test]
fn clipping() {
    let g = test_read(100);
    assert_eq!(rd(&hard_clip_to_region(&g, 103, 108)), "99 103 103 108 6H2M2D2M8H CCGG 5555 mq60 BI=NNNN BD=GHIJ");
    // region entirely inside the deletion => empty read (unmapped flag, assigned start kept, attributes dropped)
    assert_eq!(rd(&hard_clip_to_region(&g, 105, 106)), "103 100 0 0 *   mq0 BI=null BD=null");
    assert_eq!(rd(&hard_clip_to_region(&g, 200, 300)), "103 100 0 0 *   mq0 BI=null BD=null");
    assert_eq!(rd(&hard_clip_low_qual_ends(&g, 2)), "99 100 100 113 3H5M2D4M1I3M2H CCCCCGGGGTTTT 5555555555555 mq60 BI=NNNNNNNNNNNNN BD=DEFGHIJKLMNOP");
    assert_eq!(rd(&revert_soft_clipped_bases(&g)), "99 97 97 115 8M2D4M1I5M AAACCCCCGGGGTTTTAA ##!5555555555555!# mq60 BI=null BD=ABCDEFGHIJKLMNOPQR");
    assert_eq!(get_adaptor_boundary(&g), 112);
    assert_eq!(rd(&hard_clip_adaptor_sequence(&g)), "99 100 100 111 3S5M2D4M1I1M4H AAACCCCCGGGGTT ##!55555555555 mq60 BI=NNNNNNNNNNNNNN BD=ABCDEFGHIJKLMN");
    assert_eq!(rd(&hard_clip_soft_clipped_bases(&g)), "99 100 100 113 3H5M2D4M1I3M2H CCCCCGGGGTTTT 5555555555555 mq60 BI=NNNNNNNNNNNNN BD=DEFGHIJKLMNOP");
    // soft start would be -1: overhang hard clipped, start 1
    assert_eq!(rd(&revert_soft_clipped_bases(&test_read(2))), "99 1 1 17 2H6M2D4M1I5M ACCCCCGGGGTTTTAA !5555555555555!# mq60 BI=NNNNNNNNNNNNNNNN BD=CDEFGHIJKLMNOPQR");
    let e = empty_read(&g);
    assert!(e.is_empty() && is_unmapped(&e) && e.cigar.is_empty() && e.read_group == g.read_group && e.id == g.id);
}

#[test]
fn haplotype_events_and_trim() {
    let mut hap = Haplotype::with_cigar(b"ACGTTTACGGA", false, 0, &cg("4M2I3M2D2M"));
    hap.genome_location = Some(Loc::new(0, 1000, 1010));
    let r = b"ACCTACGTTGG";
    let show = |m: &EventMap| m.get_events().map(|e| format!("{}-{} {}>{}", e.start, e.stop, String::from_utf8_lossy(&e.ref_allele), String::from_utf8_lossy(&e.alt_allele))).collect::<Vec<_>>().join(",");
    let expected = "1002-1002 C>G,1003-1003 T>TTT,1006-1008 GTT>G,1010-1010 G>A";
    assert_eq!(show(&EventMap::from_haplotype_own_loc(&hap, r, 1)), expected);
    assert_eq!(show(&EventMap::from_haplotype_own_loc(&hap, r, 0)), expected);
    let t = hap.trim(Loc::new(0, 1002, 1009)).unwrap();
    assert_eq!((t.bases.as_slice(), cigar_to_string(t.cigar.as_ref().unwrap()).as_str(), t.alignment_start_hap_wrt_ref), (&b"GTTTACGG"[..], "2M2I3M2D1M", 2));
    assert!(hap.trim(Loc::new(0, 1002, 1008)).is_none());
    assert_eq!(hap.java_hash_code(), -395367569);

    let mut haps = vec![hap.clone(), Haplotype::with_cigar(r, true, 0, &cg("11M"))];
    EventMap::build_event_maps_for_haplotypes(haps.iter_mut(), r, Loc::new(0, 1000, 1010), 1);
    assert_eq!(EventMap::get_event_start_positions(haps.iter()).into_iter().collect::<Vec<_>>(), vec![1002, 1003, 1006, 1010]);
    assert_eq!(haps[1].event_map.as_ref().unwrap().get_number_of_events(), 0);
    let em = haps[0].event_map.as_ref().unwrap();
    assert_eq!(em.get_overlapping_events(1007).len(), 1);
    assert_eq!(em.get_overlapping_events(1009).len(), 0);
    // Hash/Eq: bases-only hash, eq also looks at is_ref
    use std::collections::HashSet;
    let set: HashSet<Haplotype> = [Haplotype::new(b"ACGT", false), Haplotype::new(b"acgt", false), Haplotype::new(b"ACGT", true)].into_iter().collect();
    assert_eq!(set.len(), 2);
}

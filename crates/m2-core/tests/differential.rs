//! Randomised differential test against the real GATK 4.6.1.0 implementation.
//!
//! `tests/data/java_differential.tsv` was produced by `tests/data/Gen.java`
//! (`java -cp gatk-package-4.6.1.0-local.jar Gen.java out.tsv 400`): each line is
//! `FUNCTION \t args... \t -> \t result`, where result is `EXC` if the Java method threw.
//! The Rust port must return the same value, or panic exactly when Java threw.

use std::panic::{catch_unwind, AssertUnwindSafe};

use m2_core::alignment::*;
use m2_core::cigar::*;
use m2_core::clipping::*;
use m2_core::haplotype::*;
use m2_core::read_utils::*;
use m2_core::*;

fn cg(s: &str) -> Cigar { cigar_from_str(s) }
fn cs(c: &[CigarElement]) -> String { cigar_to_string(c) }
fn int(s: &str) -> i64 { s.parse().unwrap() }
fn res(r: CigarBuilderResult) -> String { format!("{}|{}|{}", cs(&r.cigar), r.leading_deletion_bases_removed, r.trailing_deletion_bases_removed) }
fn q33(s: &str) -> Option<Vec<u8>> { if s == "~" { None } else { Some(s.bytes().map(|b| b - 33).collect()) } }
fn to33(q: &Option<Vec<u8>>) -> String { match q { None => "~".into(), Some(v) => v.iter().map(|b| (b + 33) as char).collect() } }
fn unbr(s: &str) -> &[u8] { s[1..s.len() - 1].as_bytes() }

fn parse_read(s: &str) -> Read {
    let f: Vec<&str> = s.split('|').collect();
    assert_eq!(f.len(), 12, "{s}");
    Read {
        name: "r".into(), flags: int(f[0]) as u16, tid: int(f[1]) as i32, start: int(f[2]), mapq: int(f[3]) as u8, cigar: cg(f[4]),
        bases: f[5].as_bytes().to_vec(), quals: q33(f[6]).unwrap(), mate_tid: int(f[7]) as i32, mate_start: int(f[8]), tlen: int(f[9]) as i32,
        sample: 0, read_group: 0, base_ins_quals: q33(f[10]), base_del_quals: q33(f[11]), id: 7, _reserved: (),
    }
}
fn ser_read(r: &Read) -> String {
    format!("{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}", r.flags, r.tid, r.start, r.mapq, cs(&r.cigar), String::from_utf8_lossy(&r.bases), to33(&Some(r.quals.clone())),
        r.mate_tid, r.mate_start, r.tlen, to33(&r.base_ins_quals), to33(&r.base_del_quals))
}
fn evs<'a, I: IntoIterator<Item = &'a Event>>(es: I) -> String {
    let mut s = String::from("[");
    for e in es { s += &format!("{}:{}:{}:{};", e.start, e.stop, String::from_utf8_lossy(&e.ref_allele), String::from_utf8_lossy(&e.alt_allele)); }
    s + "]"
}
fn b(x: bool) -> u8 { x as u8 }
/// Java Double.toString for the simple values used in the fixture (always has a decimal point)
fn jdouble(x: f64) -> String { if x.fract() == 0.0 { format!("{x:.1}") } else { format!("{x}") } }

fn run(fn_name: &str, a: &[&str]) -> String {
    match fn_name {
        "CB" => res(CigarBuilder::new(a[0] == "1").add_all(&cg(a[1])).make_and_record_deletions_removed_result()),
        "ISGOOD" => b(is_good(&cg(a[0]))).to_string(),
        "REVSOFT" => cs(&revert_soft_clips(&cg(a[0]))),
        "CTI" => cs(&convert_terminal_insertion_to_soft_clip(&cg(a[0]))),
        "COUNTS" => { let c = cg(a[0]); format!("{},{},{},{},{},{},{}", count_unclipped_read_bases(&c), count_aligned_bases(&c), count_ref_bases_and_clips(&c, 0, c.len()),
            count_ref_bases_and_soft_clips(&c, 0, c.len()), cs(&remove_clips_and_padding(&c)), cs(&invert_cigar(&c)), b(contains_n_operator(&c))) }
        "CCB" => { let c = cg(a[0]); format!("{},{},{},{},{}", count_clipped_bases_tail_op(&c, Tail::Left, CigarOp::S), count_clipped_bases_tail_op(&c, Tail::Left, CigarOp::H),
            count_clipped_bases_tail_op(&c, Tail::Right, CigarOp::S), count_clipped_bases_tail_op(&c, Tail::Right, CigarOp::H), count_clipped_bases(&c)) }
        "RTD" => cs(&remove_trailing_deletions(&cg(a[0]))),
        "APPENDCLIP" => cs(&append_clipped_elements_from_cigar_to_cigar(&cg(a[0]), &cg(a[1]))),
        "CLIPCIG" => cs(&clip_cigar(&cg(a[0]), int(a[1]) as i32, int(a[2]) as i32, if a[3] == "H" { CigarOp::H } else { CigarOp::S })),
        "ASHIFT" => alignment_start_shift(&cg(a[0]), int(a[1]) as i32).to_string(),
        "TRIMREF" => res(trim_cigar_by_reference(&cg(a[0]), int(a[1]) as i32, int(a[2]) as i32)),
        "TRIMBASES" => res(trim_cigar_by_bases(&cg(a[0]), int(a[1]) as i32, int(a[2]) as i32)),
        "RSORH" => read_start_on_reference_haplotype(&cg(a[0]), int(a[1]) as i32).to_string(),
        "CABAO" => calc_alignment_byte_array_offset(&cg(a[0]), int(a[1]) as i32, a[2] == "1", int(a[3]) as i32, int(a[4]) as i32).to_string(),
        "ISINDEL" => b(is_inside_deletion(&cg(a[0]), int(a[1]) as i32)).to_string(),
        "CADOR" => compute_associated_dist_on_read(&cg(a[0]), int(a[1]) as i32, int(a[2]) as i32, a[3] == "1").to_string(),
        "GRIFRC" => { let (i, op) = get_read_index_for_reference_coordinate(int(a[1]), &cg(a[0]), int(a[2])); format!("{},{}", i, op.map(|o| o.to_char().to_string()).unwrap_or("null".into())) }
        "APPLY" => cs(&apply_cigar_to_cigar(&cg(a[0]), &cg(a[1]))),
        "LALIGN" => res(left_align_indels(&cg(a[0]), a[1].as_bytes(), a[2].as_bytes(), int(a[3]) as i32)),
        "GBCRI" => match get_bases_covering_ref_interval(int(a[0]) as i32, int(a[1]) as i32, a[2].as_bytes(), int(a[3]) as i32, &cg(a[4])) {
            None => "NULL".into(), Some(v) => format!("[{}]", String::from_utf8_lossy(&v)) },
        "SOFT" => { let r = parse_read(a[0]); format!("{},{},{},{},{},{},{},{},{},{},{}", get_soft_start(&r), get_soft_end(&r), get_adaptor_boundary(&r), b(has_well_defined_fragment_size(&r)),
            get_unclipped_start(&r), get_unclipped_end(&r), get_start(&r), get_end(&r), get_stranded_unclipped_start(&r), b(is_f1r2(&r)), b(is_f2r1(&r))) }
        "HCTR" => ser_read(&hard_clip_to_region(&parse_read(a[0]), int(a[1]), int(a[2]))),
        "SCTR" => ser_read(&soft_clip_to_region_including_clipped_bases(&parse_read(a[0]), int(a[1]), int(a[2]))),
        "HCLQ" => ser_read(&hard_clip_low_qual_ends(&parse_read(a[0]), int(a[1]) as u8)),
        "SCLQ" => ser_read(&soft_clip_low_qual_ends(&parse_read(a[0]), int(a[1]) as u8)),
        "REVERT" => ser_read(&revert_soft_clipped_bases(&parse_read(a[0]))),
        "HCAS" => ser_read(&hard_clip_adaptor_sequence(&parse_read(a[0]))),
        "HCSC" => ser_read(&hard_clip_soft_clipped_bases(&parse_read(a[0]))),
        "HCL" => ser_read(&hard_clip_by_reference_coordinates_left_tail(&parse_read(a[0]), int(a[1]))),
        "HCR" => ser_read(&hard_clip_by_reference_coordinates_right_tail(&parse_read(a[0]), int(a[1]))),
        "HCB" => ser_read(&hard_clip_both_ends_by_reference_coordinates(&parse_read(a[0]), int(a[1]), int(a[2]))),
        "SCRC" => ser_read(&soft_clip_by_read_coordinates(&parse_read(a[0]), int(a[1]) as i32, int(a[2]) as i32)),
        "ONE2ONE" => { let (bs, qs) = get_bases_and_base_qualities_aligned_one_to_one(&parse_read(a[0])); let mut s = String::new();
            for x in bs { s += &format!("{} ", x as i8); } s.push('|'); for x in qs { s += &format!("{} ", x as i8); } s }
        "HQSC" => count_high_quality_soft_clips(&parse_read(a[0]), int(a[1]) as u8).to_string(),
        "BASEAT" => { let r = parse_read(a[0]); let p = int(a[1]); let f = |o: Option<u8>| o.map(|x| x.to_string()).unwrap_or("none".into());
            format!("{},{},{}", f(get_read_base_at_reference_coordinate(&r, p)), f(get_read_base_quality_at_reference_coordinate(&r, p)), b(is_base_inside_adaptor(&r, p))) }
        "MMC" => { let mc = get_mismatch_count_range(&parse_read(a[0]), unbr(a[1]), int(a[2]) as i32, int(a[3]) as i32, int(a[4]) as i32); format!("{},{}", mc.num_mismatches, mc.mismatch_qualities) }
        "EVENTS" | "OVL" => {
            let mut h = Haplotype::new(unbr(a[2]), false);
            h.alignment_start_hap_wrt_ref = int(a[3]) as i32;
            h.set_cigar(&cg(a[0]));
            let r = unbr(a[1]);
            let ls = int(a[4]);
            let em = EventMap::from_haplotype(&h, r, Loc::new(0, ls, ls + (r.len() as i64 - 1).max(0)), int(a[5]) as i32);
            if fn_name == "EVENTS" { evs(em.get_events()) } else { evs(em.get_overlapping_events(int(a[6]))) }
        }
        "TRIM" | "HASH" | "INS" => {
            if fn_name == "HASH" { return Haplotype::new(a[0].as_bytes(), false).java_hash_code().to_string(); }
            let c = cg(a[0]);
            let ls = int(a[2]);
            let trim = fn_name == "TRIM";
            let mut h = Haplotype::new(a[1].as_bytes(), trim && a[4] == "1");
            h.set_cigar(&c);
            h.genome_location = Some(Loc::new(0, ls, ls + cigar_ref_len(&c) - 1));
            if trim {
                h.alignment_start_hap_wrt_ref = int(a[3]) as i32;
                h.score = a[5].parse().unwrap();
                h.kmer_size = int(a[6]) as i32;
                match h.trim(Loc::new(0, int(a[7]), int(a[8]))) {
                    None => "NULL".into(),
                    Some(t) => { let l = t.genome_location.unwrap(); format!("{}|{}|{}|{}|{}|{}|{}|{}", String::from_utf8_lossy(&t.bases), cs(t.cigar.as_ref().unwrap()), l.start, l.end, t.alignment_start_hap_wrt_ref, b(t.is_ref), jdouble(t.score), t.kmer_size) }
                }
            } else {
                match h.insert_allele(a[3].as_bytes(), a[4].as_bytes(), int(a[5])) { None => "NULL".into(), Some(t) => String::from_utf8_lossy(&t.bases).into_owned() }
            }
        }
        "EVENT" => { let e = Event::new(0, int(a[0]), a[1].as_bytes(), a[2].as_bytes());
            format!("{}:{}:{}:{}:{}{}{}{}{}", e.start, e.stop, String::from_utf8_lossy(&e.ref_allele), String::from_utf8_lossy(&e.alt_allele), b(e.is_snp()), b(e.is_indel()), b(e.is_simple_insertion()), b(e.is_simple_deletion()), b(e.is_mnp())) }
        "COMPOUND" => { let st = int(a[0]); let e1 = Event::new(0, st, a[1].as_bytes(), a[2].as_bytes()); let e2 = Event::new(0, st, a[3].as_bytes(), a[4].as_bytes());
            let em = EventMap::new(vec![e1, e2]); evs(em.get_events()) }
        "EVCMP" => { let e1 = Event::new(0, int(a[0]), a[1].as_bytes(), a[2].as_bytes()); let e2 = Event::new(1, int(a[3]), a[4].as_bytes(), a[5].as_bytes());
            format!("{},{}", haplotype_event_comparator(&e1, &e2) as i8, b(e1 == e2)) }
        "HAPCMP" => { let h1 = Haplotype::new(a[0].as_bytes(), a[1] == "1"); let h2 = Haplotype::new(a[2].as_bytes(), a[3] == "1");
            format!("{},{}", Haplotype::size_and_base_order(&h1, &h2) as i8, b(h1 == h2)) }
        "CRAR" => {
            let read = parse_read(a[0]);
            let hap = Haplotype::with_cigar(a[1].as_bytes(), false, int(a[3]) as i32, &cg(a[2]));
            let r = a[4].as_bytes();
            let ref_hap = Haplotype::with_cigar(r, true, 0, &[CigarElement::new(r.len() as u32, CigarOp::M)]);
            let sw = SwAlignment { alignment_offset: int(a[6]) as i32, cigar: cg(a[7]) };
            let expected_read_bases = hard_clip_soft_clipped_bases(&read).bases;
            ser_read(&create_read_aligned_to_ref(&read, &hap, &ref_hap, int(a[5]), true, |h, rd| { assert_eq!(h, hap.bases.as_slice()); assert_eq!(rd, expected_read_bases.as_slice()); sw.clone() }))
        }
        other => panic!("unknown fixture function {other}"),
    }
}

#[test]
fn differential_against_gatk() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/java_differential.tsv");
    let text = std::fs::read_to_string(path).unwrap();
    let prev = std::panic::take_hook();
    std::panic::set_hook(Box::new(|_| {}));
    let mut failures: Vec<String> = Vec::new();
    let mut per_fn: std::collections::BTreeMap<String, (usize, usize)> = Default::default();
    let mut n = 0;
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let arrow = f.iter().position(|x| *x == "->").expect("no arrow");
        let (name, args, expected) = (f[0], &f[1..arrow], f[arrow + 1]);
        let got = catch_unwind(AssertUnwindSafe(|| run(name, args))).unwrap_or_else(|_| "EXC".to_string());
        n += 1;
        let e = per_fn.entry(name.to_string()).or_default();
        e.0 += 1;
        if got != expected {
            e.1 += 1;
            if failures.len() < 40 { failures.push(format!("{line}\n      got: {got}")); }
        }
    }
    std::panic::set_hook(prev);
    let bad: Vec<_> = per_fn.iter().filter(|(_, v)| v.1 > 0).collect();
    assert!(failures.is_empty(), "{} mismatching functions {:?}\n{}", bad.len(), bad, failures.join("\n"));
    assert!(n >= 32000, "fixture unexpectedly small: {n}");
}

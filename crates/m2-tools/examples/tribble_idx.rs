//! Writes the on-the-fly Tribble index of the VCF given as first argument to the second argument. Third argument:
//! `iff` for the index GATK IndexFeatureFile builds instead, or a `.fai` / `.dict`-like "name<TAB>length" file with
//! the sequence dictionary to store. Used to compare with the `.idx` GATK wrote next to that same file: the path,
//! size and time stamp stored in the index are then equal.
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let vcf = std::path::Path::new(&a[1]);
    let bytes = match a.get(3).map(String::as_str) {
        Some("iff") => m2_tools::tribble_index::index_feature_file_bytes(vcf).unwrap(),
        Some(fai) => {
            let dict: Vec<(String, i64)> = std::fs::read_to_string(fai).unwrap().lines().filter_map(|l| { let mut c = l.split('\t'); Some((c.next()?.to_string(), c.next()?.parse().ok()?)) }).collect();
            m2_tools::tribble_index::tribble_index_bytes(vcf, Some(&dict), None).unwrap().expect("no sequence dictionary")
        }
        None => m2_tools::tribble_index::tribble_index_bytes(vcf, None, None).unwrap().expect("no sequence dictionary"),
    };
    std::fs::write(&a[2], bytes).unwrap();
}

//! Small VCF text helpers shared by the tools: opening plain / gzip / bgzip text, splitting records.

use crate::Res;
use std::io::BufRead;
use std::path::Path;

/// Opens a text file that may be gzip/bgzip compressed.
pub fn open_text(path: &Path) -> Res<Box<dyn BufRead>> {
    m2_filter::vcf::open_text(path).map_err(|e| e.to_string().into())
}

/// Creates a text output; `.gz`/`.bgz` names are written block-gzipped.
pub fn create_text(path: &Path) -> Res<Box<dyn std::io::Write>> {
    m2_filter::vcf::create_text(path).map_err(|e| e.to_string().into())
}

/// `Allele.wouldBeSymbolicAllele`: `<...>`, breakends, single breakends.
pub fn is_symbolic(allele: &str) -> bool {
    let b = allele.as_bytes();
    if b.len() <= 1 {
        return false;
    }
    b[0] == b'<' || b[b.len() - 1] == b'>' || allele.contains('[') || allele.contains(']') || b[0] == b'.' || b[b.len() - 1] == b'.'
}

/// End of a record as htsjdk computes it: the `END` INFO value if present, else `start + len(REF) - 1`.
pub fn record_end(start: i64, ref_allele: &str, info: &str) -> i64 {
    info.split(';').find_map(|x| x.strip_prefix("END=")).and_then(|x| x.parse::<i64>().ok()).unwrap_or(start + ref_allele.len() as i64 - 1)
}

/// The value of an INFO key (`None` if absent; `Some("")` for a flag).
pub fn info_value<'a>(info: &'a str, key: &str) -> Option<&'a str> {
    for field in info.split(';') {
        if let Some(rest) = field.strip_prefix(key) {
            if rest.is_empty() {
                return Some("");
            }
            if let Some(v) = rest.strip_prefix('=') {
                return Some(v);
            }
        }
    }
    None
}

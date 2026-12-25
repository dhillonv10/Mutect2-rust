//! `gendb://` inputs: the records GATK reads from a GenomicsDB workspace, as VCF text lines.

use crate::Res;
use m2_core::reference::Reference;
use std::path::{Path, PathBuf};

/// The workspace directory of a `-V gendb://path` argument (GATK also accepts `gendb:///abs/path`).
pub fn workspace_of(variants: &Path) -> Option<PathBuf> {
    let s = variants.to_string_lossy();
    s.strip_prefix("gendb://").map(PathBuf::from)
}

/// Feeds `sink` the header lines and then the combined records of the whole workspace, in the order GATK
/// traverses it (arrays sorted by contig name and start, positions ascending within an array).
pub fn for_each_line(workspace: &Path, reference: Option<&Path>, sink: &mut dyn FnMut(&str) -> Res<()>) -> Res<()> {
    let reference = reference.ok_or("A USER ERROR has occurred: You must provide a reference if you want to load from GenomicsDB")?;
    let ws = m2_gdb::workspace::Workspace::open(workspace)?;
    let mut fasta = Reference::open(reference).map_err(|e| format!("{}: {e}", reference.display()))?;
    let mut scan = m2_gdb::query::Scan::new(&ws);
    for l in scan.header_lines() {
        sink(&l)?;
    }
    let mut failure: Option<Box<dyn std::error::Error + Send + Sync>> = None;
    for array in &ws.arrays {
        let mut ref_base = |contig: &str, pos: i64| -> Result<u8, String> {
            Ok(fasta.get_by_name(contig, pos + 1, pos + 1).and_then(|b| b.first().copied()).unwrap_or(b'N'))
        };
        let mut emit = |r: m2_gdb::query::Record| -> Result<(), String> {
            sink(&r.line).map_err(|e| {
                let m = e.to_string();
                failure = Some(e);
                m
            })
        };
        if let Err(e) = scan.scan_array(array, &mut ref_base, &mut emit) {
            return Err(failure.take().unwrap_or_else(|| e.into()));
        }
    }
    for f in &scan.skipped_info {
        eprintln!("WARNING: GenomicsDB INFO field {f} has a combine operation this port does not implement; it is left out of the records");
    }
    Ok(())
}

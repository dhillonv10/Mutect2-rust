//! The command line as the tools parse it: remote files (`gs://`, `s3://`, `http(s)://`) that a tool reads whole
//! (variant files of the companion tools, tables, interval lists, dictionaries, ...) are copied to the temporary
//! directory first and the argument is replaced by the path of the copy. Alignment files, the reference and the
//! resources of Mutect2 are not copied: they are read in place (`m2_core::remote`).
//!
//! The `##...CommandLine` header lines keep the command line as it was typed.

use std::sync::OnceLock;

static EFFECTIVE: OnceLock<Vec<String>> = OnceLock::new();

/// Tools whose `-I` is an alignment file.
const READ_TOOLS: [&str; 5] = ["Mutect2", "GetPileupSummaries", "GetNormalArtifactData", "CollectF1R2Counts", "FilterAlignmentArtifacts"];
const MUTECT2_RESOURCES: [&str; 4] = ["--germline-resource", "-pon", "--panel-of-normals", "--alleles"];
const OUTPUTS: [&str; 8] = ["-O", "--output", "-bamout", "--bam-output", "--f1r2-tar-gz", "--tumor-segmentation", "--filtering-stats", "--mutect3-dataset"];

fn localized(argv: Vec<String>) -> Result<Vec<String>, String> {
    if !argv.iter().any(|a| m2_core::remote::is_remote(a)) { return Ok(argv); }
    // `mutect2-rs -R ...` without a tool name is Mutect2
    let tool = argv.get(1).filter(|t| !t.starts_with('-')).map_or("Mutect2", |t| t.as_str()).to_string();
    let mut out = Vec::with_capacity(argv.len());
    for (i, a) in argv.iter().enumerate() {
        if i == 0 || !m2_core::remote::is_remote(a) { out.push(a.clone()); continue; }
        let option = argv[i - 1].as_str();
        let in_place = matches!(option, "-R" | "--reference")
            || (matches!(option, "-I" | "--input") && READ_TOOLS.contains(&tool.as_str()))
            || (tool == "Mutect2" && MUTECT2_RESOURCES.contains(&option));
        if in_place { out.push(a.clone()); continue; }
        if OUTPUTS.contains(&option) { return Err(format!("{option} {a}: remote output paths are not supported; write to a local file")); }
        let path = m2_core::remote::localize(a).map_err(|e| e.to_string())?;
        out.push(path.to_string_lossy().into_owned());
    }
    Ok(out)
}

/// Copies the remote files that are read whole. To be called once, first thing.
pub fn init() -> Result<(), String> {
    let v = localized(std::env::args().collect())?;
    let _ = EFFECTIVE.set(v);
    Ok(())
}

/// `std::env::args()` with the remote files that are read whole replaced by their local copies.
pub fn args() -> std::vec::IntoIter<String> {
    EFFECTIVE.get().cloned().unwrap_or_else(|| std::env::args().collect()).into_iter()
}

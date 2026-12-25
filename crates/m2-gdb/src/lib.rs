//! GenomicsDB workspaces without the native library: a reader of the TileDB fragments `GenomicsDBImport` writes,
//! the combine step GenomicsDB applies when GATK reads `gendb://` (one multi-sample VCF record per position), and a
//! writer producing workspaces GATK can read.
//!
//! GenomicsDB and its TileDB fork are MIT-licensed; this crate is a from-source reimplementation in Rust of the
//! parts GATK's Mutect2 panel-of-normals workflow touches.  No code or binaries of either are included.

pub mod import;
pub mod json;
pub mod query;
pub mod tiledb;
pub mod workspace;

pub use tiledb::Res;

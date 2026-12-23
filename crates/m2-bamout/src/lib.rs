//! `--bam-output` (`-bamout`) for the Mutect2 port (GATK 4.6.1.0): `HaplotypeBAMWriter` with
//! `HaplotypeBAMDestination` / `SAMFileDestination` as `Mutect2Engine.writeBamOutput` drives them, plus the read
//! tags Mutect2 adds on the way (`HC`, `AR`, `CR`, `XA`). See `NOTES.md`.

pub mod header;
pub mod records;
pub mod writer;

pub use header::{build_header, BamoutHeader};
pub use records::{java_hash_set_order, AuxSource, AuxValue, OutRecord, ReadAnnotation, RegionBam};
pub use writer::BamoutWriter;

/// `HaplotypeBAMWriter.WriterType` (`--bam-writer-type`)
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WriterType {
    AllPossibleHaplotypes,
    CalledHaplotypes,
    NoHaplotypes,
    CalledHaplotypesNoReads,
}

impl WriterType {
    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "ALL_POSSIBLE_HAPLOTYPES" => Some(Self::AllPossibleHaplotypes),
            "CALLED_HAPLOTYPES" => Some(Self::CalledHaplotypes),
            "NO_HAPLOTYPES" => Some(Self::NoHaplotypes),
            "CALLED_HAPLOTYPES_NO_READS" => Some(Self::CalledHaplotypesNoReads),
            _ => None,
        }
    }
    pub fn writes_haplotypes(self) -> bool { self != Self::NoHaplotypes }
    pub fn writes_reads(self) -> bool { self != Self::CalledHaplotypesNoReads }
}

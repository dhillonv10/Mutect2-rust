//! `FilterAlignmentArtifacts --bam-output`: the part of `apply` that exists only to feed the haplotype BAM -
//! local assembly of the reads supporting a variant, PairHMM likelihoods, realignment of every read to its best
//! haplotype and `HaplotypeBAMWriter` with `WriterType.ALL_POSSIBLE_HAPLOTYPES`.
//!
//! ```text
//! assemblyResult = AssemblyBasedCallerUtils.assembleReads(assemblyRegion, MTAC, ...);       // default M2ArgumentCollection, no trimming
//! reads = splitReadsBySample(samplesList, bamHeader, regionForGenotyping.getReads());
//! readLikelihoods = likelihoodCalculationEngine.computeReadLikelihoods(assemblyResult, samplesList, reads, true);
//! readLikelihoods.switchToNaturalLog();
//! readRealignments = realignReadsToTheirBestHaplotype(readLikelihoods, refHaplotype, paddedReferenceLoc, aligner, swParameters);
//! readLikelihoods.changeEvidence(readRealignments);
//! writeBamOutput(assemblyResult, readLikelihoods, new HashSet<>(readLikelihoods.alleles()), regionForGenotyping.getSpan());
//! ```
//!
//! GATK 4.6.1.0 never closes this writer (`closeTool` only closes the VCF writer), and its records are sorted in
//! memory until `close()`, so the file GATK leaves behind is empty. This port writes the file GATK would write
//! if the writer were closed; see NOTES.md for how that was checked.

use crate::Res;
use m2_active::reference::Reference;
use m2_active::MergedHeader;
use m2_assembly::{assembler, create_reference_haplotype, get_padded_reference_loc, AssemblyParams, AssemblyWorkspace};
use m2_bamout::header::{build_header_with_program, read_header_texts, ToolProgramRecord};
use m2_bamout::records::{region_records_with, AuxSource, ReadAnnotation};
use m2_bamout::{BamoutHeader, BamoutWriter, WriterType};
use m2_core::types::{Loc, Read};
use m2_likelihood::{compute_read_likelihoods_with, haplotype_alignment_tiebreaking_priority, LikelihoodParams, LikelihoodScratch};

pub struct FaaBamout {
    writer: BamoutWriter,
    source: AuxSource,
    bam_header: BamoutHeader,
    reference: Reference,
    /// contig index of the reads' dictionary -> contig index of the reference
    ref_tid: Vec<Option<i32>>,
    ws: AssemblyWorkspace,
    scratch: LikelihoodScratch,
    assembly_params: AssemblyParams,
    likelihood_params: LikelihoodParams,
}

impl FaaBamout {
    /// `new HaplotypeBAMWriter(ALL_POSSIBLE_HAPLOTYPES, path, createBamOutIndex = true, createMD5 = false, getHeaderForSAMWriter())`.
    /// `tool`: the tool's `@PG` record (`None` with `--add-output-sam-program-record false`).
    pub fn create(path: &str, bams: &[String], header: &MergedHeader, reference: &str, tool: Option<&ToolProgramRecord>) -> Res<FaaBamout> {
        let texts = read_header_texts(bams)?;
        let bam_header = build_header_with_program(&texts, true, tool)?;
        let source = AuxSource::open_with_reference(bams, header, Some(reference))?;
        let reference = Reference::open(reference).map_err(|e| e.0)?;
        let ref_tid = header.seq_dict.names.iter().map(|n| reference.dict().tid(n)).collect();
        let writer = BamoutWriter::create(path, &bam_header, true)?;
        Ok(FaaBamout {
            writer,
            source,
            bam_header,
            reference,
            ref_tid,
            ws: AssemblyWorkspace::new(),
            scratch: LikelihoodScratch::new(),
            assembly_params: AssemblyParams::default(),
            likelihood_params: LikelihoodParams::default(),
        })
    }

    /// One variant. `reads`: the finalized reads of the assembly region (`regionForGenotyping.getReads()`);
    /// `span`: the assembly window (`getSpan()`, not clipped to the contig); `padded`: the same clipped to the contig.
    pub fn add_variant(&mut self, header: &MergedHeader, reads: &[Read], span: Loc, padded: Loc) -> Res<()> {
        let contig_name = header.seq_dict.name(padded.tid);
        let ref_tid = self.ref_tid[padded.tid as usize].ok_or_else(|| format!("contig {contig_name} is not in the reference"))?;
        let contig = self.reference.contig(ref_tid).map_err(|e| e.0)?;
        let contig_len = contig.len() as i64;
        if padded.start > padded.end || padded.end > contig_len {
            return Err(format!("assembly window {contig_name}:{}-{} is outside the reference contig", padded.start, padded.end).into());
        }
        let padded_reference_loc = get_padded_reference_loc(padded, m2_assembly::params::REFERENCE_PADDING_FOR_ASSEMBLY, contig_len);
        let ref_haplotype = create_reference_haplotype(padded, padded_reference_loc, &contig);
        let haplotypes = assembler::run_local_assembly(reads, &ref_haplotype, padded, &self.assembly_params, &mut self.ws);
        let ref_index = haplotypes.iter().position(|h| h.is_ref).ok_or("no reference haplotype after assembly")?;
        let n_samples = header.samples.len();
        let lik = compute_read_likelihoods_with(&mut self.scratch, &haplotypes, ref_index, padded_reference_loc, reads.to_vec(), n_samples, &self.likelihood_params);

        let reads_by_sample: Vec<Vec<Read>> = (0..n_samples).map(|s| lik.sample_evidence(s).to_vec()).collect();
        let mut annotations: Vec<Vec<ReadAnnotation>> = reads_by_sample.iter().map(|r| Vec::with_capacity(r.len())).collect();
        // the HC tag createReadAlignedToRef sets on informative reads
        for best in lik.best_alleles_breaking_ties_with(haplotype_alignment_tiebreaking_priority) {
            let h = &lik.alleles()[best.allele_index.expect("best haplotype")];
            annotations[best.sample_index].push(ReadAnnotation { haplotype_hash: best.is_informative().then(|| h.java_hash_code()), alignment_region: padded, supported_alleles: Vec::new() });
        }
        let region = region_records_with(WriterType::AllPossibleHaplotypes, true, lik.alleles(), &[], padded_reference_loc, span, &reads_by_sample, &annotations, padded, header, &self.bam_header, &mut self.source, false)?;
        self.writer.add_region(region, (padded.tid, padded.start))?;
        Ok(())
    }

    /// Sorts and writes what is pending, closes the BAM and writes its index. Returns the number of records.
    pub fn finish(self) -> Res<u64> {
        Ok(self.writer.finish()?)
    }
}

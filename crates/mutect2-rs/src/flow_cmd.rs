//! [engine-b] Flow-based mode (`--flow-mode`, `--likelihood-calculation-engine FlowBased / FlowBasedHMM`,
//! `--flow-assembly-collapse-hmer-size`, `--flow-filter-alleles`): the glue between the command line, the reader
//! and the engines in `m2_likelihood::flow`, `m2_likelihood::collapse` and `m2_genotype::allele_filter`.

use crate::cli::Args;
use m2_active::header::MergedHeader;
use m2_assembly::AssemblyParams;
use m2_core::haplotype::Haplotype;
use m2_core::types::Read;
use m2_genotype::{GenotypingContext, RegionInput};
use m2_likelihood::collapse::{needs_collapsing, uncollapse_likelihoods, CollapsingEngine};
use m2_likelihood::AlleleLikelihoods;
use m2_likelihood::engine::{LikelihoodEngineImplementation, LikelihoodParams};
use m2_likelihood::flow::FlowReadGroupInfo;

type Res<T> = Result<T, Box<dyn std::error::Error>>;

fn flow_engine(args: &Args) -> bool { args.likelihood.implementation != LikelihoodEngineImplementation::PairHmm }

/// Before the reads are opened: the flow engines need the `tp` / `t0` tags of the reads.
pub fn init(args: &Args) {
    if flow_engine(args) {
        m2_active::bam_input::flow_tags::enable();
        // the vestigial sparse matrix format (reads with `kr` and no `tp`)
        m2_core::read_tags::want(m2_core::read_tags::FLOW_KR);
    }
}

/// `FlowBasedReadUtils.ReadGroupInfo` of every read group of the merged header.
pub fn read_group_infos(header: &MergedHeader) -> Res<Vec<FlowReadGroupInfo>> {
    header.read_groups.iter().map(|rg| {
        let attr = |k: &str| rg.attributes.iter().find(|(key, _)| key == k).map(|(_, v)| v.as_str());
        FlowReadGroupInfo::new(&rg.id, attr("PL"), attr("FO"), attr("mc")).map_err(|e| e.into())
    }).collect()
}

/// The likelihood parameters of the run: the command line values plus what comes from the header.
pub fn lik_params(args: &Args, header: &MergedHeader) -> Res<LikelihoodParams> {
    let mut lp = args.likelihood.clone();
    if flow_engine(args) { lp.flow_read_groups = std::sync::Arc::new(read_group_infos(header)?); }
    Ok(lp)
}

/// `AssemblyBasedCallerUtils.DETERMINE_COLLAPSE_THRESHOLD`
const DETERMINE_COLLAPSE_THRESHOLD: i32 = -1;

/// The assembly parameters of the run: `--flow-assembly-collapse-hmer-size -1` is resolved with
/// `AssemblyBasedCallerUtils.determineFlowAssemblyColapseHmer(header)`, the largest `mc` of the read groups.
pub fn assembly_params(args: &Args, header: &MergedHeader) -> Res<AssemblyParams> {
    let mut ap = args.assembly.clone();
    if ap.flow_assembly_collapse_hmer_size == DETERMINE_COLLAPSE_THRESHOLD {
        ap.flow_assembly_collapse_hmer_size = read_group_infos(header)?.iter().map(|rgi| rgi.max_class).fold(0, i32::max);
    }
    Ok(ap)
}

/// Whether [`after_likelihoods`] does anything.
pub fn changes_haplotypes(ap: &AssemblyParams, ctx: &GenotypingContext) -> bool { ap.flow_assembly_collapse_hmer_size > 0 || ctx.params.filter_alleles }

/// What `Mutect2Engine.callRegion` does between the read likelihoods and `callMutations` in flow mode:
/// uncollapsing of the haplotypes over long reference hmers (`--flow-assembly-collapse-hmer-size`) and the allele
/// filter (`--flow-filter-alleles`). Returns the likelihoods to genotype and, when a step ran, the haplotypes
/// before the allele filter (`uncollapsedReadLikelihoods.alleles()`, the haplotype list of the bamout).
pub fn after_likelihoods(lik: AlleleLikelihoods<Read, Haplotype>, region: &RegionInput, ap: &AssemblyParams, ctx: &GenotypingContext) -> (AlleleLikelihoods<Read, Haplotype>, Option<Vec<Haplotype>>) {
    let collapse_hmer_size = ap.flow_assembly_collapse_hmer_size;
    let filter = ctx.params.filter_alleles;
    if !changes_haplotypes(ap, ctx) { return (lik, None); }
    // the collapsing engine exists when the reference haplotype of the (untrimmed) assembly region has a long hmer
    let assembly_span = region.reference_context_window;
    let ref_haplotype_bases = &region.contig_reference[(assembly_span.start - 1) as usize..assembly_span.end as usize];
    let lik = if collapse_hmer_size > 0 && needs_collapsing(ref_haplotype_bases, collapse_hmer_size) {
        let engine = CollapsingEngine { hmer_size_threshold: collapse_hmer_size, partial_mode: ap.flow_assembly_collapse_partial_mode, full_ref: region.full_reference_with_padding,
            ref_loc: region.padded_reference_loc, sw_parameters: &ap.haplotype_to_reference_sw_parameters };
        uncollapse_likelihoods(&engine, lik)
    } else { lik };
    let uncollapsed = lik.alleles().to_vec();
    let lik = if filter {
        let mut suspicious_locations = std::collections::BTreeSet::new();
        m2_genotype::allele_filter::filter_alleles(&lik, region, &ctx.params, &mut suspicious_locations)
    } else { lik };
    (lik, Some(uncollapsed))
}

/// For the bamout: index in `uncollapsed` of every haplotype of the filtered likelihoods.
pub fn haplotype_indices(uncollapsed: &[Haplotype], alleles: &[Haplotype]) -> Vec<usize> {
    alleles.iter().map(|a| uncollapsed.iter().position(|h| h.bases == a.bases && h.is_ref == a.is_ref).expect("haplotype of the filtered likelihoods")).collect()
}

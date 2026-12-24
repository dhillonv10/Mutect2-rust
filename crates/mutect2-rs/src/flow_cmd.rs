//! [engine-b] Flow-based mode (`--flow-mode`, `--likelihood-calculation-engine FlowBased / FlowBasedHMM`,
//! `--flow-assembly-collapse-hmer-size`, `--flow-filter-alleles`): the glue between the command line, the reader
//! and the engines in `m2_likelihood::flow`, `m2_likelihood::collapse` and `m2_genotype::allele_filter`.

use crate::cli::Args;
use m2_active::header::MergedHeader;
use m2_likelihood::engine::{LikelihoodEngineImplementation, LikelihoodParams};
use m2_likelihood::flow::FlowReadGroupInfo;

type Res<T> = Result<T, Box<dyn std::error::Error>>;

fn flow_engine(args: &Args) -> bool { args.likelihood.implementation != LikelihoodEngineImplementation::PairHmm }

/// Before the reads are opened: the flow engines need the `tp` / `t0` tags of the reads.
pub fn init(args: &Args) {
    if flow_engine(args) { m2_active::bam_input::flow_tags::enable(); }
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

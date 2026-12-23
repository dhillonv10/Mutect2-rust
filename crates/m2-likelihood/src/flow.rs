//! Flow-based likelihood arguments (`tools/FlowBasedArgumentCollection` +
//! `tools/walkers/haplotypecaller/FlowBasedAlignmentArgumentCollection`, GATK 4.6.1.0).

/// `FlowBasedAlignmentArgumentCollection` (Mutect2's `MTAC.fbargs`); `Default` = the GATK defaults.
#[derive(Clone, Debug, PartialEq)]
pub struct FlowBasedArgs {
    /// `--flow-use-t0-tag` (false)
    pub use_t0_tag: bool,
    /// `--flow-remove-non-single-base-pair-indels` (false)
    pub remove_longer_than_one_indels: bool,
    /// `--flow-remove-one-zero-probs` (false)
    pub remove_one_to_zero_probs: bool,
    /// `--flow-quantization-bins` (121)
    pub probability_quantization: i32,
    /// `--flow-fill-empty-bins-value` (0.001)
    pub filling_value: f64,
    /// `--flow-symmetric-indel-probs` (false)
    pub symmetric_indels: bool,
    /// `--flow-report-insertion-or-deletion` (false)
    pub only_ins_or_del: bool,
    /// `--flow-disallow-probs-larger-than-call` (false)
    pub disallow_larger_probs: bool,
    /// `--flow-lump-probs` (false)
    pub lump_probs: bool,
    /// `--flow-retain-max-n-probs-base-format` (false)
    pub retain_max_n_probs: bool,
    /// `--flow-probability-scaling-factor` (10)
    pub probability_scaling_factor: i32,
    /// `--flow-order-cycle-length` (4)
    pub flow_order_cycle_length: i32,
    /// `--flow-matrix-mods` (none)
    pub flow_matrix_mods: Option<String>,
    /// `--keep-boundary-flows` (false)
    pub keep_boundary_flows: bool,
    /// `--flow-likelihood-parallel-threads` (0): no effect on the results
    pub flow_likelihood_parallel_threads: i32,
    /// `--flow-likelihood-optimized-comp` (false)
    pub flow_likelihood_optimized_comp: bool,
    /// `--trim-to-haplotype` (true)
    pub trim_to_haplotype: bool,
    /// `--exact-matching` (false)
    pub exact_matching: bool,
}

impl Default for FlowBasedArgs {
    fn default() -> Self {
        FlowBasedArgs {
            use_t0_tag: false, remove_longer_than_one_indels: false, remove_one_to_zero_probs: false, probability_quantization: 121,
            filling_value: 0.001, symmetric_indels: false, only_ins_or_del: false, disallow_larger_probs: false, lump_probs: false,
            retain_max_n_probs: false, probability_scaling_factor: 10, flow_order_cycle_length: 4, flow_matrix_mods: None,
            keep_boundary_flows: false, flow_likelihood_parallel_threads: 0, flow_likelihood_optimized_comp: false,
            trim_to_haplotype: true, exact_matching: false,
        }
    }
}

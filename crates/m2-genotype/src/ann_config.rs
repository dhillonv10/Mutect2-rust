//! Which annotations run: `GATKAnnotationPluginDescriptor` (`--annotation`, `--annotation-group`,
//! `--annotations-to-exclude`, `--disable-tool-default-annotations`, `--enable-all-annotations`) for the 55
//! annotation classes GATK 4.6.1.0 offers under Mutect2, their groups, and their VCF header lines.

/// Every annotation class of `gatk Mutect2 --annotation`, in `String.compareTo` order of the class names (the order
/// of `GATKAnnotationPluginDescriptor.getResolvedInstances`).
#[allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
#[repr(u8)]
pub enum Ann {
    AS_BaseQualityRankSumTest, AS_FisherStrand, AS_InbreedingCoeff, AS_MappingQualityRankSumTest, AS_QualByDepth, AS_RMSMappingQuality,
    AS_ReadPosRankSumTest, AS_StrandBiasMutectAnnotation, AS_StrandOddsRatio, AlleleFraction, AllelePseudoDepth, AssemblyComplexity,
    BaseQuality, BaseQualityHistogram, BaseQualityRankSumTest, ChromosomeCounts, ClippingRankSumTest, CountNs, Coverage, CycleSkipStatus,
    DepthPerAlleleBySample, DepthPerSampleHC, ExcessHet, FisherStrand, FragmentDepthPerAlleleBySample, FragmentLength, GcContent,
    GenotypeSummaries, HaplotypeFilteringAnnotation, HmerIndelLength, HmerIndelNuc, HmerMotifs, InbreedingCoeff, IndelClassify, IndelLength,
    LikelihoodRankSumTest, MappingQuality, MappingQualityRankSumTest, MappingQualityZero, OrientationBiasReadCounts, OriginalAlignment,
    PossibleDeNovo, QualByDepth, RMSMappingQuality, RawGtCount, ReadPosRankSumTest, ReadPosition, ReferenceBases, SampleList,
    StrandBiasBySample, StrandOddsRatio, TandemRepeat, TransmittedSingleton, UniqueAltReadCount, VariantType,
}

/// `(class name, annotation groups)`: the groups are the interfaces the class itself declares and their
/// super-interfaces (`GATKAnnotationPluginDescriptor.populateAnnotationGroups` does not look at superclasses).
pub const ANNOTATIONS: [(&str, &[&str]); 55] = [
    ("AS_BaseQualityRankSumTest", &["AS_StandardAnnotation"]),
    ("AS_FisherStrand", &["AS_StandardAnnotation"]),
    ("AS_InbreedingCoeff", &["AlleleSpecificAnnotation", "AS_StandardAnnotation", "InfoFieldAnnotation", "VariantAnnotation"]),
    ("AS_MappingQualityRankSumTest", &["AS_StandardAnnotation"]),
    ("AS_QualByDepth", &["AlleleSpecificAnnotation", "AS_StandardAnnotation", "InfoFieldAnnotation", "ReducibleAnnotation", "VariantAnnotation"]),
    ("AS_RMSMappingQuality", &["AlleleSpecificAnnotation", "AS_StandardAnnotation", "InfoFieldAnnotation", "ReducibleAnnotation", "VariantAnnotation"]),
    ("AS_ReadPosRankSumTest", &["AS_StandardAnnotation"]),
    ("AS_StrandBiasMutectAnnotation", &["AlleleSpecificAnnotation", "InfoFieldAnnotation", "StandardMutectAnnotation", "VariantAnnotation"]),
    ("AS_StrandOddsRatio", &["AS_StandardAnnotation"]),
    ("AlleleFraction", &["GenotypeAnnotation", "VariantAnnotation"]),
    ("AllelePseudoDepth", &["GenotypeAnnotation", "VariantAnnotation"]),
    ("AssemblyComplexity", &["AlleleSpecificAnnotation", "JumboInfoAnnotation", "VariantAnnotation"]),
    ("BaseQuality", &["StandardMutectAnnotation"]),
    ("BaseQualityHistogram", &["InfoFieldAnnotation", "VariantAnnotation"]),
    ("BaseQualityRankSumTest", &["StandardAnnotation"]),
    ("ChromosomeCounts", &["InfoFieldAnnotation", "StandardAnnotation", "VariantAnnotation"]),
    ("ClippingRankSumTest", &[]),
    ("CountNs", &["InfoFieldAnnotation", "VariantAnnotation"]),
    ("Coverage", &["InfoFieldAnnotation", "StandardAnnotation", "StandardMutectAnnotation", "VariantAnnotation"]),
    ("CycleSkipStatus", &["StandardFlowBasedAnnotation"]),
    ("DepthPerAlleleBySample", &["GenotypeAnnotation", "StandardAnnotation", "StandardMutectAnnotation", "VariantAnnotation"]),
    ("DepthPerSampleHC", &["GenotypeAnnotation", "StandardHCAnnotation", "StandardMutectAnnotation", "VariantAnnotation"]),
    ("ExcessHet", &["InfoFieldAnnotation", "StandardAnnotation", "VariantAnnotation"]),
    ("FisherStrand", &["StandardAnnotation"]),
    ("FragmentDepthPerAlleleBySample", &["JumboGenotypeAnnotation", "StandardMutectAnnotation", "VariantAnnotation"]),
    ("FragmentLength", &["StandardMutectAnnotation"]),
    ("GcContent", &["StandardFlowBasedAnnotation"]),
    ("GenotypeSummaries", &["InfoFieldAnnotation", "VariantAnnotation"]),
    ("HaplotypeFilteringAnnotation", &["JumboInfoAnnotation", "VariantAnnotation"]),
    ("HmerIndelLength", &["StandardFlowBasedAnnotation"]),
    ("HmerIndelNuc", &["StandardFlowBasedAnnotation"]),
    ("HmerMotifs", &["StandardFlowBasedAnnotation"]),
    ("InbreedingCoeff", &["InfoFieldAnnotation", "StandardAnnotation", "VariantAnnotation"]),
    ("IndelClassify", &["StandardFlowBasedAnnotation"]),
    ("IndelLength", &["StandardFlowBasedAnnotation"]),
    ("LikelihoodRankSumTest", &[]),
    ("MappingQuality", &["StandardMutectAnnotation"]),
    ("MappingQualityRankSumTest", &["StandardAnnotation"]),
    ("MappingQualityZero", &["InfoFieldAnnotation", "VariantAnnotation"]),
    ("OrientationBiasReadCounts", &["JumboGenotypeAnnotation", "StandardMutectAnnotation", "VariantAnnotation"]),
    ("OriginalAlignment", &["InfoFieldAnnotation", "VariantAnnotation"]),
    ("PossibleDeNovo", &["InfoFieldAnnotation", "VariantAnnotation"]),
    ("QualByDepth", &["InfoFieldAnnotation", "StandardAnnotation", "VariantAnnotation"]),
    ("RMSMappingQuality", &["InfoFieldAnnotation", "ReducibleAnnotation", "StandardAnnotation", "VariantAnnotation"]),
    ("RawGtCount", &["InfoFieldAnnotation", "ReducibleAnnotation", "VariantAnnotation"]),
    ("ReadPosRankSumTest", &["StandardAnnotation"]),
    ("ReadPosition", &["StandardMutectAnnotation"]),
    ("ReferenceBases", &["InfoFieldAnnotation", "VariantAnnotation"]),
    ("SampleList", &["InfoFieldAnnotation", "VariantAnnotation"]),
    ("StrandBiasBySample", &["GenotypeAnnotation", "StandardMutectAnnotation", "VariantAnnotation"]),
    ("StrandOddsRatio", &["StandardAnnotation"]),
    ("TandemRepeat", &["InfoFieldAnnotation", "StandardMutectAnnotation", "VariantAnnotation"]),
    ("TransmittedSingleton", &["InfoFieldAnnotation", "VariantAnnotation"]),
    ("UniqueAltReadCount", &["AlleleSpecificAnnotation", "InfoFieldAnnotation", "VariantAnnotation"]),
    ("VariantType", &["StandardFlowBasedAnnotation"]),
];

/// The annotation groups GATK knows (`--annotation-group`).
pub const GROUPS: [&str; 12] = ["AlleleSpecificAnnotation", "AS_StandardAnnotation", "GenotypeAnnotation", "InfoFieldAnnotation", "JumboGenotypeAnnotation",
    "JumboInfoAnnotation", "ReducibleAnnotation", "StandardAnnotation", "StandardFlowBasedAnnotation", "StandardHCAnnotation", "StandardMutectAnnotation", "VariantAnnotation"];

/// `Mutect2Engine.getStandardMutect2AnnotationGroups()`
pub const TOOL_DEFAULT_GROUP: &str = "StandardMutectAnnotation";

impl Ann {
    pub fn from_index(i: usize) -> Ann { assert!(i < 55); unsafe { std::mem::transmute::<u8, Ann>(i as u8) } }
    pub fn name(self) -> &'static str { ANNOTATIONS[self as usize].0 }
    pub fn groups(self) -> &'static [&'static str] { ANNOTATIONS[self as usize].1 }
    pub fn parse(name: &str) -> Option<Ann> { ANNOTATIONS.iter().position(|a| a.0 == name).map(Ann::from_index) }
    pub fn all() -> impl Iterator<Item = Ann> { (0..55).map(Ann::from_index) }
    pub fn is_tool_default(self) -> bool { self.groups().contains(&TOOL_DEFAULT_GROUP) }
    /// `PedigreeAnnotation` subclasses
    pub fn is_pedigree(self) -> bool { matches!(self, Ann::ExcessHet | Ann::InbreedingCoeff | Ann::PossibleDeNovo | Ann::TransmittedSingleton) }
    /// `FlowAnnotatorBase` subclasses
    pub fn is_flow(self) -> bool {
        matches!(self, Ann::CycleSkipStatus | Ann::GcContent | Ann::HmerIndelLength | Ann::HmerIndelNuc | Ann::HmerMotifs | Ann::IndelClassify | Ann::IndelLength | Ann::VariantType)
    }
}

/// The annotation arguments as given on the command line (`GATKAnnotationArgumentCollection` and the arguments of
/// the individual annotation classes).
#[derive(Clone, Debug)]
pub struct AnnotationArgs {
    /// `--annotation` / `-A`
    pub enabled: Vec<String>,
    /// `--annotation-group` / `-G`
    pub groups: Vec<String>,
    /// `--annotations-to-exclude` / `-AX`
    pub excluded: Vec<String>,
    /// `--disable-tool-default-annotations`
    pub disable_tool_default: bool,
    /// `--enable-all-annotations`
    pub enable_all: bool,
    /// `--dirichlet-prior-pseudo-count` (AllelePseudoDepth), default 1.0
    pub dirichlet_prior_pseudo_count: f64,
    /// `--dirichlet-keep-prior-in-count` (AllelePseudoDepth), default false
    pub dirichlet_keep_prior_in_count: bool,
    /// `--pseudo-count-weight-decay-rate` (AllelePseudoDepth), default 1.0
    pub pseudo_count_weight_decay_rate: f64,
    /// `--assembly-complexity-reference-mode` (AssemblyComplexity), default false
    pub assembly_complexity_reference_mode: bool,
    /// `--flow-order-for-annotations`
    pub flow_order: Vec<String>,
    /// `--pedigree` / `--founder-id` were given (they only matter for validation: no pedigree annotation emits
    /// anything on Mutect2 genotypes, which carry no genotype likelihoods)
    pub pedigree_given: bool,
    /// dependent arguments given on the command line: `(argument, owning annotation)`
    pub dependent_given: Vec<(&'static str, Ann)>,
}

impl Default for AnnotationArgs {
    fn default() -> Self {
        AnnotationArgs { enabled: Vec::new(), groups: Vec::new(), excluded: Vec::new(), disable_tool_default: false, enable_all: false, dirichlet_prior_pseudo_count: 1.0,
                         dirichlet_keep_prior_in_count: false, pseudo_count_weight_decay_rate: 1.0, assembly_complexity_reference_mode: false, flow_order: Vec::new(),
                         pedigree_given: false, dependent_given: Vec::new() }
    }
}

/// The resolved annotation set of a run.
#[derive(Clone, Debug)]
pub struct AnnotationConfig {
    /// resolved instances, in class-name order
    pub enabled: Vec<Ann>,
    mask: u64,
    pub args: AnnotationArgs,
    /// warnings GATK logs while resolving (redundant / unknown-to-the-tool annotations)
    pub warnings: Vec<String>,
}

impl AnnotationConfig {
    #[inline] pub fn has(&self, a: Ann) -> bool { self.mask & (1u64 << (a as u8)) != 0 }

    /// Is this exactly the default Mutect2 set (so that the fast default code path can be used)?
    pub fn is_tool_default(&self) -> bool { self.enabled.iter().copied().eq(Ann::all().filter(|a| a.is_tool_default())) }

    /// Is this the default set plus `OriginalAlignment` (what `--mitochondria-mode` runs)?
    pub fn is_tool_default_plus_original_alignment(&self) -> bool {
        self.enabled.iter().copied().eq(Ann::all().filter(|a| a.is_tool_default() || *a == Ann::OriginalAlignment))
    }

    /// `GATKAnnotationPluginDescriptor.validateAndResolvePlugins` + `getResolvedInstances`. Errors carry GATK's message.
    pub fn resolve(args: &AnnotationArgs) -> Result<AnnotationConfig, String> {
        let dups = |v: &[String]| -> Vec<String> {
            let mut d: Vec<String> = Vec::new();
            for (i, x) in v.iter().enumerate() { if v[..i].contains(x) && !d.contains(x) { d.push(x.clone()); } }
            d
        };
        let d = dups(&args.enabled);
        if !d.is_empty() { return Err(format!("The annotation(s) are enabled more than once: {}", d.join(", "))); }
        let d = dups(&args.excluded);
        if !d.is_empty() { return Err(format!("The annotation(s) are disabled more than once: {}", d.join(", "))); }
        let both: Vec<&String> = args.enabled.iter().filter(|e| args.excluded.contains(e)).collect();
        if !both.is_empty() { return Err(format!("The annotation(s): {} are both enabled and disabled", both.iter().map(|s| s.as_str()).collect::<Vec<_>>().join(", "))); }
        let mut warnings = Vec::new();
        for s in &args.excluded {
            match Ann::parse(s) {
                None => return Err(format!("Disabled annotation ({s}) does not exist")),
                Some(a) if !a.is_tool_default() => warnings.push(format!("Disabled annotation ({s}) is not enabled by this tool")),
                _ => {}
            }
        }
        if args.groups.iter().any(|g| g == TOOL_DEFAULT_GROUP) { warnings.push(format!("Redundant enabled annotation group ({TOOL_DEFAULT_GROUP}) is enabled for this tool by default")); }
        for s in &args.enabled { if Ann::parse(s).is_none() { return Err(format!("Unrecognized annotation name: {s}")); } }
        for g in &args.groups { if !GROUPS.contains(&g.as_str()) { return Err(format!("Unrecognized annotation group name: {g}")); } }

        let mut mask = 0u64;
        if !args.disable_tool_default { for a in Ann::all().filter(|a| a.is_tool_default()) { mask |= 1 << (a as u8); } }
        for g in &args.groups { for a in Ann::all().filter(|a| a.groups().contains(&g.as_str())) { mask |= 1 << (a as u8); } }
        if args.enable_all { mask = (1u64 << 55) - 1; } else { for s in &args.enabled { mask |= 1 << (Ann::parse(s).unwrap() as u8); } }
        for s in &args.excluded { mask &= !(1u64 << (Ann::parse(s).unwrap() as u8)); }
        let enabled: Vec<Ann> = Ann::all().filter(|a| mask & (1u64 << (*a as u8)) != 0).collect();

        // Barclay: an argument of a plugin class is only allowed if the plugin was asked for (by name, as a tool
        // default or through a group; --enable-all-annotations does not count)
        for &(arg, owner) in &args.dependent_given {
            let allowed = args.enabled.iter().any(|e| e == owner.name()) || owner.is_tool_default() || args.groups.iter().any(|g| owner.groups().contains(&g.as_str()));
            if !allowed { return Err(format!("Argument \"{arg}\" is only valid when the argument \"{}\" is specified", owner.name())); }
            if args.excluded.iter().any(|e| e == owner.name()) { return Err(format!("Values were supplied for ({}) that is also disabled", owner.name())); }
        }
        if args.pedigree_given && !enabled.iter().any(|a| a.is_pedigree()) {
            return Err("Pedigree argument \"pedigree\" or \"founder-id\" was specified without a pedigree annotation being requested, (eg: ExcessHet, InbreedingCoeff, PossibleDeNovo, TransmittedSingleton))".to_string());
        }
        if !args.flow_order.is_empty() && !enabled.iter().any(|a| a.is_flow()) {
            return Err("Flow argument \"flow-order-for-annotations\" was specified without a flow based annotation being requested, (eg: CycleSkipStatus, GcContent, HmerIndelLength, HmerIndelNuc, HmerMotifs, IndelClassify, IndelLength, VariantType))".to_string());
        }
        Ok(AnnotationConfig { enabled, mask, args: args.clone(), warnings })
    }

    /// The `##INFO` / `##FORMAT` lines of the enabled annotations (`VariantAnnotatorEngine.getVCFAnnotationDescriptions(false)`).
    pub fn header_lines(&self) -> Vec<&'static str> {
        let mut v = Vec::new();
        for a in &self.enabled { v.extend_from_slice(crate::ann_header::ANNOTATION_HEADER_LINES[*a as usize]); }
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table_is_sorted_like_java_and_matches_the_enum() {
        for w in ANNOTATIONS.windows(2) { assert!(w[0].0 < w[1].0, "{} {}", w[0].0, w[1].0); }
        assert_eq!(Ann::parse("VariantType"), Some(Ann::VariantType));
        assert_eq!(Ann::parse("AS_BaseQualityRankSumTest"), Some(Ann::AS_BaseQualityRankSumTest));
        assert_eq!(Ann::TandemRepeat.name(), "TandemRepeat");
        assert_eq!(Ann::AllelePseudoDepth.name(), "AllelePseudoDepth");
        assert_eq!(Ann::RawGtCount.name(), "RawGtCount");
    }

    #[test]
    fn resolution() {
        let d = AnnotationConfig::resolve(&AnnotationArgs::default()).unwrap();
        assert!(d.is_tool_default());
        assert_eq!(d.enabled.len(), 12);
        let c = AnnotationConfig::resolve(&AnnotationArgs { enabled: vec!["OriginalAlignment".into()], ..Default::default() }).unwrap();
        assert!(!c.is_tool_default() && c.is_tool_default_plus_original_alignment());
        let c = AnnotationConfig::resolve(&AnnotationArgs { enable_all: true, excluded: vec!["Coverage".into()], ..Default::default() }).unwrap();
        assert_eq!(c.enabled.len(), 54);
        assert!(!c.has(Ann::Coverage) && c.has(Ann::VariantType));
        let c = AnnotationConfig::resolve(&AnnotationArgs { disable_tool_default: true, groups: vec!["StandardHCAnnotation".into()], ..Default::default() }).unwrap();
        assert_eq!(c.enabled, vec![Ann::DepthPerSampleHC]);
        for bad in [AnnotationArgs { enabled: vec!["Nope".into()], ..Default::default() }, AnnotationArgs { excluded: vec!["Nope".into()], ..Default::default() },
                    AnnotationArgs { groups: vec!["Nope".into()], ..Default::default() }, AnnotationArgs { enabled: vec!["CountNs".into(), "CountNs".into()], ..Default::default() },
                    AnnotationArgs { enabled: vec!["CountNs".into()], excluded: vec!["CountNs".into()], ..Default::default() },
                    AnnotationArgs { pedigree_given: true, ..Default::default() }, AnnotationArgs { flow_order: vec!["TGCA".into()], ..Default::default() },
                    AnnotationArgs { dependent_given: vec![("dirichlet-prior-pseudo-count", Ann::AllelePseudoDepth)], ..Default::default() }] {
            assert!(AnnotationConfig::resolve(&bad).is_err());
        }
    }
}

//! `Funcotation` and its two implementations, `GencodeFuncotation` and `TableFuncotation`.

use crate::{FErr, FRes};

/// `GencodeFuncotation.VariantClassification`, in the order of the Java enum.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Vc {
    CouldNotDetermine,
    Intron,
    FivePrimeUtr,
    ThreePrimeUtr,
    Igr,
    FivePrimeFlank,
    ThreePrimeFlank,
    Missense,
    Nonsense,
    Nonstop,
    Silent,
    SpliceSite,
    InFrameDel,
    InFrameIns,
    FrameShiftIns,
    FrameShiftDel,
    StartCodonSnp,
    StartCodonIns,
    StartCodonDel,
    DeNovoStartInFrame,
    DeNovoStartOutFrame,
    Rna,
    Lincrna,
}

pub const ALL_VC: [Vc; 23] = [
    Vc::CouldNotDetermine,
    Vc::Intron,
    Vc::FivePrimeUtr,
    Vc::ThreePrimeUtr,
    Vc::Igr,
    Vc::FivePrimeFlank,
    Vc::ThreePrimeFlank,
    Vc::Missense,
    Vc::Nonsense,
    Vc::Nonstop,
    Vc::Silent,
    Vc::SpliceSite,
    Vc::InFrameDel,
    Vc::InFrameIns,
    Vc::FrameShiftIns,
    Vc::FrameShiftDel,
    Vc::StartCodonSnp,
    Vc::StartCodonIns,
    Vc::StartCodonDel,
    Vc::DeNovoStartInFrame,
    Vc::DeNovoStartOutFrame,
    Vc::Rna,
    Vc::Lincrna,
];

impl Vc {
    pub fn name(self) -> &'static str {
        match self {
            Vc::CouldNotDetermine => "COULD_NOT_DETERMINE",
            Vc::Intron => "INTRON",
            Vc::FivePrimeUtr => "FIVE_PRIME_UTR",
            Vc::ThreePrimeUtr => "THREE_PRIME_UTR",
            Vc::Igr => "IGR",
            Vc::FivePrimeFlank => "FIVE_PRIME_FLANK",
            Vc::ThreePrimeFlank => "THREE_PRIME_FLANK",
            Vc::Missense => "MISSENSE",
            Vc::Nonsense => "NONSENSE",
            Vc::Nonstop => "NONSTOP",
            Vc::Silent => "SILENT",
            Vc::SpliceSite => "SPLICE_SITE",
            Vc::InFrameDel => "IN_FRAME_DEL",
            Vc::InFrameIns => "IN_FRAME_INS",
            Vc::FrameShiftIns => "FRAME_SHIFT_INS",
            Vc::FrameShiftDel => "FRAME_SHIFT_DEL",
            Vc::StartCodonSnp => "START_CODON_SNP",
            Vc::StartCodonIns => "START_CODON_INS",
            Vc::StartCodonDel => "START_CODON_DEL",
            Vc::DeNovoStartInFrame => "DE_NOVO_START_IN_FRAME",
            Vc::DeNovoStartOutFrame => "DE_NOVO_START_OUT_FRAME",
            Vc::Rna => "RNA",
            Vc::Lincrna => "LINCRNA",
        }
    }

    pub fn from_name(s: &str) -> Option<Vc> {
        ALL_VC.iter().copied().find(|v| v.name() == s)
    }

    pub fn default_severity(self) -> i32 {
        match self {
            Vc::CouldNotDetermine => 99,
            Vc::Intron => 10,
            Vc::FivePrimeUtr | Vc::ThreePrimeUtr => 6,
            Vc::Igr => 20,
            Vc::FivePrimeFlank => 15,
            Vc::ThreePrimeFlank => 16,
            Vc::Missense | Vc::InFrameDel | Vc::InFrameIns | Vc::DeNovoStartInFrame => 1,
            Vc::Nonsense | Vc::Nonstop | Vc::DeNovoStartOutFrame => 0,
            Vc::Silent => 5,
            Vc::SpliceSite | Vc::Rna | Vc::Lincrna => 4,
            Vc::FrameShiftIns | Vc::FrameShiftDel => 2,
            Vc::StartCodonSnp | Vc::StartCodonIns | Vc::StartCodonDel => 3,
        }
    }
}

pub const GENCODE_FIELDS: [&str; 22] = [
    "hugoSymbol",
    "ncbiBuild",
    "chromosome",
    "start",
    "end",
    "variantClassification",
    "secondaryVariantClassification",
    "variantType",
    "refAllele",
    "tumorSeqAllele1",
    "tumorSeqAllele2",
    "genomeChange",
    "annotationTranscript",
    "transcriptStrand",
    "transcriptExon",
    "transcriptPos",
    "cDnaChange",
    "codonChange",
    "proteinChange",
    "gcContent",
    "referenceContext",
    "otherTranscripts",
];

#[derive(Clone, Debug, Default, PartialEq)]
pub struct GencodeFuncotation {
    pub hugo_symbol: Option<String>,
    pub ncbi_build: Option<String>,
    pub chromosome: Option<String>,
    pub start: i64,
    pub end: i64,
    pub variant_classification: Option<Vc>,
    pub secondary_variant_classification: Option<Vc>,
    pub variant_type: Option<&'static str>,
    pub ref_allele: Option<String>,
    pub tumor_seq_allele2: Option<String>,
    pub genome_change: Option<String>,
    pub annotation_transcript: Option<String>,
    pub transcript_strand: Option<&'static str>,
    pub transcript_exon: Option<i32>,
    pub transcript_start_pos: Option<i64>,
    pub transcript_end_pos: Option<i64>,
    pub cdna_change: Option<String>,
    pub codon_change: Option<String>,
    pub protein_change: Option<String>,
    pub gc_content: Option<f64>,
    pub reference_context: Option<String>,
    pub other_transcripts: Option<Vec<String>>,
    pub data_source_name: String,
    pub locus_level: Option<i32>,
    /// ordinal of the APPRIS tag
    pub appris_rank: Option<usize>,
    pub transcript_length: Option<i64>,
    pub version: String,
    pub gene_transcript_type: Option<String>,
    /// (short field name, value)
    pub overrides: Vec<(String, String)>,
}

/// `Double.toString` for the values a GC content takes (0, 1 and fractions written without an exponent).
pub fn java_double(x: f64) -> String {
    format!("{x:?}")
}

impl GencodeFuncotation {
    pub fn prefix(&self) -> String {
        format!("{}_{}_", self.data_source_name, self.version)
    }

    pub fn field_names(&self) -> Vec<String> {
        let p = self.prefix();
        GENCODE_FIELDS.iter().map(|f| format!("{p}{f}")).collect()
    }

    pub fn has_field(&self, name: &str) -> bool {
        let p = self.prefix();
        GENCODE_FIELDS.iter().any(|f| *f == name || name.strip_prefix(p.as_str()) == Some(*f))
    }

    /// `GencodeFuncotation.getField` for a short field name.
    pub fn short_field(&self, short: &str) -> Option<String> {
        if let Some((_, v)) = self.overrides.iter().rev().find(|(k, _)| k == short) {
            return Some(v.clone());
        }
        let s = |o: &Option<String>| o.clone().unwrap_or_default();
        Some(match short {
            "hugoSymbol" => match &self.hugo_symbol {
                Some(h) if !h.is_empty() => h.clone(),
                _ => "Unknown".to_string(),
            },
            "ncbiBuild" => s(&self.ncbi_build),
            "chromosome" => s(&self.chromosome),
            "start" => self.start.to_string(),
            "end" => self.end.to_string(),
            "variantClassification" => self.variant_classification.map(|v| v.name().to_string()).unwrap_or_default(),
            "secondaryVariantClassification" => self.secondary_variant_classification.map(|v| v.name().to_string()).unwrap_or_default(),
            "variantType" => self.variant_type.unwrap_or_default().to_string(),
            "refAllele" | "tumorSeqAllele1" => s(&self.ref_allele),
            "tumorSeqAllele2" => s(&self.tumor_seq_allele2),
            "genomeChange" => s(&self.genome_change),
            "annotationTranscript" => s(&self.annotation_transcript),
            "transcriptStrand" => self.transcript_strand.unwrap_or_default().to_string(),
            "transcriptExon" => self.transcript_exon.map(|e| e.to_string()).unwrap_or_default(),
            "transcriptPos" => match (self.transcript_start_pos, self.transcript_end_pos) {
                (None, _) => String::new(),
                (Some(a), Some(b)) if a == b => a.to_string(),
                (Some(a), Some(b)) => format!("{a}_{b}"),
                (Some(a), None) => format!("{a}_null"),
            },
            "cDnaChange" => s(&self.cdna_change),
            "codonChange" => s(&self.codon_change),
            "proteinChange" => s(&self.protein_change),
            "gcContent" => self.gc_content.map(java_double).unwrap_or_default(),
            "referenceContext" => s(&self.reference_context),
            "otherTranscripts" => self.other_transcripts.as_ref().map(|o| o.join("/")).unwrap_or_default(),
            _ => return None,
        })
    }

    pub fn field(&self, name: &str) -> FRes<String> {
        let p = self.prefix();
        let short = name.strip_prefix(p.as_str()).unwrap_or(name);
        self.short_field(short).ok_or_else(|| FErr::Fatal(format!("org.broadinstitute.hellbender.exceptions.GATKException: GencodeFuncotation: Does not contain field: {name}")))
    }

    pub fn set_override(&mut self, name: &str, value: &str) -> FRes<()> {
        let p = self.prefix();
        let short = name.strip_prefix(p.as_str()).unwrap_or(name);
        if !GENCODE_FIELDS.contains(&short) {
            return Err(FErr::Fatal(format!("A USER ERROR has occurred: Attempted to override invalid field in this GencodeFuncotation: {name} (value was: {value})")));
        }
        self.overrides.push((short.to_string(), value.to_string()));
        Ok(())
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TableFuncotation {
    pub data_source_name: String,
    pub fields: Vec<(String, String)>,
    pub alt_allele: String,
}

impl TableFuncotation {
    /// `TableFuncotation.create(names, values, altAllele, dataSourceName, metadata)`; a repeated name keeps its
    /// first position and takes the last value (`LinkedHashMap.put`).
    pub fn create(names: &[String], values: &[String], alt: &str, source: &str) -> FRes<TableFuncotation> {
        if names.len() != values.len() {
            return Err(FErr::Fatal("A USER ERROR has occurred: Bad input: Field names and Field values are of different lengths!  This must not be!".to_string()));
        }
        let mut fields: Vec<(String, String)> = Vec::with_capacity(names.len());
        for (n, v) in names.iter().zip(values) {
            match fields.iter_mut().find(|(k, _)| k == n) {
                Some(e) => e.1 = v.clone(),
                None => fields.push((n.clone(), v.clone())),
            }
        }
        Ok(TableFuncotation { data_source_name: source.to_string(), fields, alt_allele: alt.to_string() })
    }

    pub fn get(&self, name: &str) -> Option<&str> {
        self.fields.iter().find(|(k, _)| k == name).map(|(_, v)| v.as_str())
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum Funcotation {
    Gencode(Box<GencodeFuncotation>),
    Table(TableFuncotation),
}

impl Funcotation {
    /// `getAltAllele()` as the text of the allele
    pub fn alt_allele(&self) -> &str {
        match self {
            Funcotation::Gencode(g) => g.tumor_seq_allele2.as_deref().unwrap_or(""),
            Funcotation::Table(t) => &t.alt_allele,
        }
    }

    pub fn data_source_name(&self) -> &str {
        match self {
            Funcotation::Gencode(g) => &g.data_source_name,
            Funcotation::Table(t) => &t.data_source_name,
        }
    }

    pub fn field_names(&self) -> Vec<String> {
        match self {
            Funcotation::Gencode(g) => g.field_names(),
            Funcotation::Table(t) => t.fields.iter().map(|(k, _)| k.clone()).collect(),
        }
    }

    pub fn has_field(&self, name: &str) -> bool {
        match self {
            Funcotation::Gencode(g) => g.has_field(name),
            Funcotation::Table(t) => t.fields.iter().any(|(k, _)| k == name),
        }
    }

    pub fn field(&self, name: &str) -> FRes<String> {
        match self {
            Funcotation::Gencode(g) => g.field(name),
            Funcotation::Table(t) => t.get(name).map(|s| s.to_string()).ok_or_else(|| FErr::Fatal(format!("org.broadinstitute.hellbender.exceptions.GATKException: TableFuncotation: Does not contain field: {name}"))),
        }
    }

    /// `setFieldSerializationOverrideValues`
    pub fn set_overrides(&mut self, overrides: &[(String, String)]) -> FRes<()> {
        for (k, v) in overrides {
            match self {
                Funcotation::Gencode(g) => g.set_override(k, v)?,
                Funcotation::Table(t) => match t.fields.iter_mut().find(|(n, _)| n == k) {
                    Some(e) => e.1 = v.clone(),
                    None => {
                        return Err(FErr::Fatal(format!(
                            "org.broadinstitute.hellbender.exceptions.GATKException: Attempted to override a field that is not contained in this TableFuncotation: {k} is not one of [{}]",
                            t.fields.iter().map(|(n, _)| n.as_str()).collect::<Vec<_>>().join(",")
                        )))
                    }
                },
            }
        }
        Ok(())
    }
}

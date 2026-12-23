//! Stand-ins used when the crate is built without the `vendored-bwa` feature.
use crate::{BwaError, BwaMemAlignment, IndexAlgorithm};

pub struct BwaMemIndex(());
pub struct BwaMemAligner<'a>(&'a BwaMemIndex);

impl BwaMemIndex {
    pub fn open(_image: &str) -> Result<Self, BwaError> {
        Err(BwaError::NotBuilt)
    }
    pub fn contig_names(&self) -> Vec<String> {
        Vec::new()
    }
    pub fn contig_lengths(&self) -> Vec<i32> {
        Vec::new()
    }
}

impl<'a> BwaMemAligner<'a> {
    pub fn new(index: &'a BwaMemIndex) -> Self {
        BwaMemAligner(index)
    }
    pub fn set_min_seed_length(&mut self, _v: i32) {}
    pub fn set_drop_ratio(&mut self, _v: f32) {}
    pub fn set_split_factor(&mut self, _v: f32) {}
    pub fn set_flag(&mut self, _v: i32) {}
    pub fn flag(&self) -> i32 {
        0
    }
    pub fn align_seqs(&self, _sequences: &[&[u8]]) -> Vec<Vec<BwaMemAlignment>> {
        let _ = self.0;
        Vec::new()
    }
}

pub fn create_index_image_from_fasta(_fasta: &str, _image: &str, _algo: IndexAlgorithm) -> Result<(), BwaError> {
    Err(BwaError::NotBuilt)
}
pub fn create_index_image_from_index_files(_prefix: &str, _image: &str) -> Result<(), BwaError> {
    Err(BwaError::NotBuilt)
}

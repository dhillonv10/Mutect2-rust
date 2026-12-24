//! The F1R2 collector driven from outside the Mutect2 traversal (GATK `CollectF1R2Counts`, a `LocusWalker`
//! that hands every pileup of all samples to `F1R2CountsCollector`).

use crate::f1r2::{F1r2Collector, F1r2Params, F1r2Sink};
use crate::libs::PileupElement;
use crate::mutect_active::Pileup;
use crate::Result;
use m2_core::types::Read;
use std::path::Path;

/// A pileup given as a slice of (read, element).
struct SlicePileup<'a>(&'a [(&'a Read, PileupElement)]);

impl Pileup for SlicePileup<'_> {
    fn len(&self) -> usize { self.0.len() }
    fn for_each<F: FnMut(&Read, &PileupElement)>(&self, is_normal: &[bool], want_normal: bool, mut f: F) {
        for (read, pe) in self.0 {
            if is_normal[read.sample as usize] != want_normal { continue; }
            f(read, pe);
        }
    }
}

/// `F1R2CountsCollector` over all samples of the header, with its output files.
pub struct StandaloneF1r2 {
    collector: F1r2Collector,
    sink: F1r2Sink,
    is_normal: Vec<bool>,
    loci_since_flush: usize,
}

impl StandaloneF1r2 {
    /// `samples`: all sample names of the reads in canonical order (`Read::sample` indexes it).
    pub fn new(params: F1r2Params, samples: &[String]) -> Result<StandaloneF1r2> {
        let is_normal = vec![false; samples.len()];
        Ok(StandaloneF1r2 { collector: F1r2Collector::new(params.clone(), samples, &is_normal), sink: F1r2Sink::new(params, samples, &is_normal)?, is_normal, loci_since_flush: 0 })
    }

    /// `F1R2CountsCollector.process(pileup, referenceContext)`; loci must arrive in genomic order.
    /// `contig`: normalised bases of the whole contig, `pos`: 1-based locus.
    pub fn process(&mut self, elements: &[(&Read, PileupElement)], pos: i64, contig: &[u8]) -> Result<()> {
        self.collector.process(&SlicePileup(elements), &self.is_normal, pos, contig);
        self.loci_since_flush += 1;
        if self.loci_since_flush >= 1 << 16 {
            self.loci_since_flush = 0;
            let c = self.collector.take();
            self.sink.absorb(c)?;
        }
        Ok(())
    }

    /// `writeHistograms()` + `closeAndArchiveFiles()`
    pub fn finish<P: AsRef<Path>>(mut self, output: P) -> Result<()> {
        let c = self.collector.take();
        self.sink.absorb(c)?;
        self.sink.finish(output)
    }
}

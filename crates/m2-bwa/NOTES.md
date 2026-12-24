# m2-bwa

BWA-MEM for `FilterAlignmentArtifacts`: the Rust counterpart of GATK's `gatk-bwamem-jni` 1.0.4 (`BwaMemIndex`,
`BwaMemAligner`, `BwaMemAlignment`) and of the tool `BwaMemIndexImageCreator`.

## Licence situation

* `vendor/bwa/` - 15 `.c` files and their headers copied unmodified from https://github.com/lh3/bwa, branch
  `Apache2`, commit `cb950614ce7217788780b9a8d445c64cd4d8f62e`. That is exactly the commit the Makefile of
  `gatk-bwamem-jni` checks out (`BWA_MEM_COMMIT`), i.e. the code inside GATK's `libbwa.Linux.so`. The branch is
  licensed Apache-2.0 (`vendor/bwa/LICENSE.txt`); several files carry MIT headers (bntseq, bwt, bwtindex, ksw,
  utils, khash, kseq, ksort, kvec, is.c) and kbtree.h a BSD one. No file of that commit mentions the GPL. BWA's
  `master` branch is GPL-3 and was not used.
* `vendor/shim/m2bwa_shim.c` - adapted from `jnibwa.c` and the JNI entry points of `gatk-bwamem-jni`
  (BSD 3-Clause, Broad Institute; text in `vendor/shim/LICENSE.gatk-bwamem-jni`).
* `vendor/shim/m2bwa_rename.h` - generated: `#define sym m2bwa_sym` for the 206 global symbols of the bwa objects,
  force-included when compiling them, because htslib (linked into the same binary) has its own copies of klib
  (`ksprintf`, `ksw_*`, ...). The bwa sources themselves are not edited.
* Feature `vendored-bwa` (default) compiles all of this with the `cc` crate (flags of bwa's Makefile plus
  `-fcommon`, needed for `rle.h` with current compilers) and links `libz`. Without the feature nothing under
  `vendor/` is compiled and every entry point returns `BwaError::NotBuilt`.

## Public API

```rust
pub struct BwaMemIndex;            // mmap'ed image; Send + Sync
impl BwaMemIndex { pub fn open(image: &str) -> Result<Self, BwaError>;
                   pub fn contig_names(&self) -> Vec<String>; pub fn contig_lengths(&self) -> Vec<i32>; }
pub struct BwaMemAligner<'a> { pub opts: MemOpt, .. }   // MemOpt = bwa's mem_opt_t (repr(C))
impl BwaMemAligner<'_> { pub fn new(index) -> Self;      // mem_opt_init() defaults
                         pub fn set_min_seed_length / set_drop_ratio / set_split_factor / set_flag;
                         pub fn align_seqs(&self, seqs: &[&[u8]]) -> Vec<Vec<BwaMemAlignment>>; }
pub struct BwaMemAlignment { sam_flag, ref_id, ref_start, ref_end, seq_start, seq_end, map_qual, n_mismatches,
                             aligner_score, suboptimal_score, cigar, md_tag, xa_tag, mate_ref_id, mate_ref_start, template_len }
pub fn decode_alignments(buf: &[i32], n_sequences: usize) -> Vec<Vec<BwaMemAlignment>>;  // the JNI's flat buffer
pub fn create_index_image_from_fasta(fasta, image, IndexAlgorithm) -> Result<(), BwaError>;  // bwa index + image
pub fn create_index_image_from_index_files(prefix, image) -> Result<(), BwaError>;
pub const fn available() -> bool;
```

The call path is the JNI's: `mem_process_seqs` on single-end sequences with the option struct, `mem_fmt_fnc`
replaced by the "BAM-ish" formatter, results decoded as `BwaMemAligner.alignSeqs` does.

## Deviations / not ported

* Paired-end alignment (`alignPairs`, insert-size statistics of JNI versions after 1.0.4) is not exposed; only the
  option setters FilterAlignmentArtifacts uses have named methods (all options are reachable through `opts`).
* bwa calls `exit()` on I/O errors and corrupt images (as in GATK, where it takes the JVM down).
* x86-64 only: `ksw.c` uses SSE2 intrinsics.
* The index image written here differs from GATK's in a few dozen bytes (41 of 194,523,770 for chr20+21): bwa
  serializes structs that contain heap pointers. Those bytes are ignored on load and differ between two GATK runs
  as well. Images from either tool work in both.

## How it was tested

* A Java harness on the GATK jar (`BwaMemAligner.alignSeqs` through GATK's own `libbwa.Linux.so`) dumped every
  field of every alignment: 3,000 sequences (31-500 bp; substitutions, indels, chimeras, random and low-complexity
  sequences, both strands) on GATK's test image `human_g1k_v37.20.2000000.3000000.img` with three option sets
  (FilterAlignmentArtifacts' `-k 14 -D 0.2 -r 0.5` with `MEM_F_ALL`; bwa defaults; `-k 10 -D 0.1 -r 0.3`), and
  3,000 on a chr20+21 image built by GATK and on one built by this crate (25,656 alignments). All dumps identical.
* `tests/align.rs`: 300 sequences, two option sets, on an image built in the test from a 300 kb FASTA; expected
  dumps from the same harness on GATK's image of that FASTA (1,985 + 365 alignments).

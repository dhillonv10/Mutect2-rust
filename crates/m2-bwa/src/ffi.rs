//! In-process BWA-MEM through the vendored C sources (feature `vendored-bwa`).
use crate::{decode_alignments, BwaError, BwaMemAlignment, IndexAlgorithm};
use std::ffi::{c_char, c_int, c_void, CStr, CString};

extern "C" {
    fn m2bwa_build_index(fasta: *const c_char, prefix: *const c_char, algo: c_int) -> c_int;
    fn m2bwa_create_image(prefix: *const c_char, image: *const c_char) -> c_int;
    fn m2bwa_open_index(image: *const c_char) -> *mut c_void;
    fn m2bwa_destroy_index(idx: *mut c_void) -> c_int;
    fn m2bwa_n_contigs(idx: *mut c_void) -> c_int;
    fn m2bwa_contig_name(idx: *mut c_void, i: c_int) -> *const c_char;
    fn m2bwa_contig_len(idx: *mut c_void, i: c_int) -> c_int;
    fn m2bwa_default_opts() -> *mut c_void;
    fn m2bwa_opts_size() -> usize;
    fn m2bwa_free(p: *mut c_void);
    fn m2bwa_align(idx: *mut c_void, opts: *mut c_void, seqs: *mut c_char, size: *mut usize) -> *mut c_void;
}

/// Layout of bwa's `mem_opt_t` (bwamem.h); the JNI's Java side pokes the same offsets.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct MemOpt {
    pub a: c_int,
    pub b: c_int,
    pub o_del: c_int,
    pub e_del: c_int,
    pub o_ins: c_int,
    pub e_ins: c_int,
    pub pen_unpaired: c_int,
    pub pen_clip5: c_int,
    pub pen_clip3: c_int,
    pub w: c_int,
    pub zdrop: c_int,
    pub max_mem_intv: u64,
    pub t: c_int,
    pub flag: c_int,
    pub min_seed_len: c_int,
    pub min_chain_weight: c_int,
    pub max_chain_extend: c_int,
    pub split_factor: f32,
    pub split_width: c_int,
    pub max_occ: c_int,
    pub max_chain_gap: c_int,
    pub n_threads: c_int,
    pub chunk_size: c_int,
    pub mask_level: f32,
    pub drop_ratio: f32,
    pub xa_drop_ratio: f32,
    pub mask_level_redun: f32,
    pub map_q_coef_len: f32,
    pub map_q_coef_fac: c_int,
    pub max_ins: c_int,
    pub max_matesw: c_int,
    pub max_xa_hits: c_int,
    pub max_xa_hits_alt: c_int,
    pub mat: [i8; 25],
}

/// `BwaMemIndex`: a memory-mapped index image (`.img`).
pub struct BwaMemIndex {
    ptr: *mut c_void,
}

// the index is read-only after loading; bwa's aligner keeps all per-call state on its own stack/heap
unsafe impl Send for BwaMemIndex {}
unsafe impl Sync for BwaMemIndex {}

fn cstr(s: &str) -> Result<CString, BwaError> {
    CString::new(s).map_err(|_| BwaError::Message(format!("path contains a NUL byte: {s:?}")))
}

impl BwaMemIndex {
    pub fn open(image: &str) -> Result<Self, BwaError> {
        let meta = std::fs::metadata(image).map_err(|e| BwaError::Message(format!("can't read BWA-MEM index image {image}: {e}")))?;
        if meta.len() == 0 {
            return Err(BwaError::Message(format!("BWA-MEM index image {image} is empty")));
        }
        assert_eq!(unsafe { m2bwa_opts_size() }, std::mem::size_of::<MemOpt>(), "mem_opt_t layout mismatch");
        let c = cstr(image)?;
        let ptr = unsafe { m2bwa_open_index(c.as_ptr()) };
        if ptr.is_null() {
            return Err(BwaError::Message(format!("can't open BWA-MEM index image {image}")));
        }
        Ok(BwaMemIndex { ptr })
    }

    /// `BwaMemIndex.getReferenceContigNames()`
    pub fn contig_names(&self) -> Vec<String> {
        let n = unsafe { m2bwa_n_contigs(self.ptr) };
        (0..n).map(|i| unsafe { CStr::from_ptr(m2bwa_contig_name(self.ptr, i)) }.to_string_lossy().into_owned()).collect()
    }

    pub fn contig_lengths(&self) -> Vec<i32> {
        let n = unsafe { m2bwa_n_contigs(self.ptr) };
        (0..n).map(|i| unsafe { m2bwa_contig_len(self.ptr, i) }).collect()
    }
}

impl Drop for BwaMemIndex {
    fn drop(&mut self) {
        unsafe {
            m2bwa_destroy_index(self.ptr);
        }
    }
}

/// `BwaMemAligner`: alignment options plus the index they are used with.
pub struct BwaMemAligner<'a> {
    index: &'a BwaMemIndex,
    pub opts: MemOpt,
}

impl<'a> BwaMemAligner<'a> {
    /// Default options are bwa's `mem_opt_init()`.
    pub fn new(index: &'a BwaMemIndex) -> Self {
        let opts = unsafe {
            let p = m2bwa_default_opts();
            let o = *(p as *const MemOpt);
            m2bwa_free(p);
            o
        };
        BwaMemAligner { index, opts }
    }
    pub fn set_min_seed_length(&mut self, v: i32) {
        self.opts.min_seed_len = v;
    }
    pub fn set_drop_ratio(&mut self, v: f32) {
        self.opts.drop_ratio = v;
    }
    pub fn set_split_factor(&mut self, v: f32) {
        self.opts.split_factor = v;
    }
    pub fn set_flag(&mut self, v: i32) {
        self.opts.flag = v;
    }
    pub fn flag(&self) -> i32 {
        self.opts.flag
    }

    /// `BwaMemAligner.alignSeqs`: all alignments of every sequence (one list per sequence, in input order).
    pub fn align_seqs(&self, sequences: &[&[u8]]) -> Vec<Vec<BwaMemAlignment>> {
        let mut buf: Vec<u8> = Vec::with_capacity(4 + sequences.iter().map(|s| s.len() + 1).sum::<usize>());
        buf.extend_from_slice(&(sequences.len() as u32).to_ne_bytes());
        for s in sequences {
            // a NUL inside a sequence would end the C string early, exactly as it does in the JNI
            buf.extend_from_slice(s);
            buf.push(0);
        }
        let mut opts = self.opts;
        let mut size = 0usize;
        let out = unsafe { m2bwa_align(self.index.ptr, &mut opts as *mut MemOpt as *mut c_void, buf.as_mut_ptr() as *mut c_char, &mut size) };
        let ints: Vec<i32> = unsafe { std::slice::from_raw_parts(out as *const i32, size / 4) }.to_vec();
        unsafe { m2bwa_free(out) };
        decode_alignments(&ints, sequences.len())
    }
}

fn algo_code(a: IndexAlgorithm) -> c_int {
    match a {
        IndexAlgorithm::Auto => 0,
        IndexAlgorithm::Rb2 => 1,
        IndexAlgorithm::Is => 3,
    }
}

/// `BwaMemIndex.createIndexImageFromIndexFiles`
pub fn create_index_image_from_index_files(prefix: &str, image: &str) -> Result<(), BwaError> {
    for ext in [".amb", ".ann", ".bwt", ".pac", ".sa"] {
        let f = format!("{prefix}{ext}");
        match std::fs::metadata(&f) {
            Ok(m) if m.len() > 0 => {}
            _ => return Err(BwaError::Message(format!("missing or empty BWA index file {f}"))),
        }
    }
    let (p, i) = (cstr(prefix)?, cstr(image)?);
    match unsafe { m2bwa_create_image(p.as_ptr(), i.as_ptr()) } {
        0 => Ok(()),
        _ => Err(BwaError::Message(format!("failed to create index image {image} from {prefix}"))),
    }
}

/// `BwaMemIndex.createIndexImageFromFastaFile`: `bwa index` into a temporary prefix, then the image.
pub fn create_index_image_from_fasta(fasta: &str, image: &str, algo: IndexAlgorithm) -> Result<(), BwaError> {
    if !std::path::Path::new(fasta).is_file() {
        return Err(BwaError::Message(format!("can't read reference fasta {fasta}")));
    }
    let dir = std::env::temp_dir().join(format!("m2bwa-index-{}-{}", std::process::id(), std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_nanos()).unwrap_or(0)));
    std::fs::create_dir_all(&dir).map_err(|e| BwaError::Message(format!("can't create {}: {e}", dir.display())))?;
    let prefix = dir.join("ref").to_string_lossy().into_owned();
    let (f, p) = (cstr(fasta)?, cstr(&prefix)?);
    let rc = unsafe { m2bwa_build_index(f.as_ptr(), p.as_ptr(), algo_code(algo)) };
    let result = if rc != 0 { Err(BwaError::Message(format!("bwa index failed on {fasta}"))) } else { create_index_image_from_index_files(&prefix, image) };
    let _ = std::fs::remove_dir_all(&dir);
    result
}

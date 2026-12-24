fn main() {
    println!("cargo:rerun-if-changed=vendor");
    println!("cargo:rerun-if-changed=build.rs");
    #[cfg(feature = "vendored-bwa")]
    {
        // same object list as gatk-bwamem-jni's Makefile: bwa's LOBJS plus bwtindex/rle/rope/bwt/is
        let files = [
            "utils.c", "kthread.c", "kstring.c", "ksw.c", "bwt.c", "bntseq.c", "bwa.c", "bwamem.c", "bwamem_pair.c",
            "bwamem_extra.c", "malloc_wrap.c", "bwtindex.c", "rle.c", "rope.c", "is.c",
        ];
        let mut b = cc::Build::new();
        for f in files {
            b.file(format!("vendor/bwa/{f}"));
        }
        b.file("vendor/shim/m2bwa_shim.c");
        b.include("vendor/bwa");
        // prefix every global symbol of bwa (clashes with the klib copies inside htslib otherwise)
        b.flag("-include").flag("vendor/shim/m2bwa_rename.h");
        // flags of bwa's own Makefile (-g -Wall -Wno-unused-function -O2 -DHAVE_PTHREAD -DUSE_MALLOC_WRAPPERS)
        b.define("HAVE_PTHREAD", None).define("USE_MALLOC_WRAPPERS", None);
        b.opt_level(2).warnings(false).flag_if_supported("-fcommon");
        b.compile("m2bwa");
        println!("cargo:rustc-link-lib=z");
        println!("cargo:rustc-link-lib=pthread");
        println!("cargo:rustc-link-lib=m");
    }
}

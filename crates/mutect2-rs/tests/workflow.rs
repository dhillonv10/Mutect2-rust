//! The workflow tools around Mutect2 in the Broad `mutect2.wdl` and mitochondria WDLs (`SplitIntervals`, `MergeVcfs`,
//! ...) against outputs of GATK 4.6.1.0 and its bundled Picard.
//!
//! Fixtures: `crates/m2-tools/tests/data/workflow` (inputs and the files GATK / Picard wrote for them). Every
//! comparison is byte for byte; VCF headers are compared without the command-line lines.

use std::path::{Path, PathBuf};
use std::process::Command;

fn fx(name: &str) -> String { Path::new(env!("CARGO_MANIFEST_DIR")).join("../m2-tools/tests/data").join(name).to_string_lossy().to_string() }

/// A fresh scratch directory for one test.
fn scratch(test: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("mutect2-rs-workflow-{}-{test}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn run(args: &[&str]) {
    let out = Command::new(env!("CARGO_BIN_EXE_mutect2-rs")).args(args).output().expect("cannot run mutect2-rs");
    assert!(out.status.success(), "mutect2-rs {args:?} failed: {}", String::from_utf8_lossy(&out.stderr));
}

#[allow(dead_code)]
fn run_err(args: &[&str]) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_mutect2-rs")).args(args).output().expect("cannot run mutect2-rs");
    assert!(!out.status.success(), "mutect2-rs {args:?} should fail");
    String::from_utf8_lossy(&out.stderr).to_string()
}

fn p(d: &Path, name: &str) -> String { d.join(name).to_string_lossy().to_string() }

/// VCF text without the command-line header lines
fn vcf_text(path: &str) -> String {
    let bytes = if path.ends_with(".gz") { m2_tools::vcf_index::read_bgzf(Path::new(path)).unwrap() } else { std::fs::read(path).unwrap() };
    String::from_utf8(bytes).unwrap().lines().filter(|l| !l.starts_with("##GATKCommandLine") && !l.starts_with("##Mutect2RsCommandLine")).map(|l| format!("{l}\n")).collect()
}

fn same_vcf(got: &str, expected: &str) {
    let (a, b) = (vcf_text(got), vcf_text(expected));
    if a != b {
        let line = a.lines().zip(b.lines()).position(|(x, y)| x != y).unwrap_or(a.lines().count().min(b.lines().count()));
        panic!("{got} differs from {expected} at line {}:\n got      {:?}\n expected {:?}", line + 1, a.lines().nth(line), b.lines().nth(line));
    }
}

/// A Tribble index without the path of the indexed file and its modification time.
fn idx_body(path: &str) -> Vec<u8> {
    let data = std::fs::read(path).unwrap();
    let end = 12 + data[12..].iter().position(|b| *b == 0).unwrap();
    [&data[..12], &data[end..end + 9], &data[end + 17..]].concat()
}

/// Every file of `expected_dir` was written to `got_dir` with the same bytes, and nothing else.
fn same_dir(got_dir: &Path, expected_dir: &str) {
    let names = |d: &Path| { let mut v: Vec<String> = std::fs::read_dir(d).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().to_string()).collect(); v.sort(); v };
    let expected = names(Path::new(expected_dir));
    assert_eq!(names(got_dir), expected, "files of {expected_dir}");
    for n in expected {
        assert!(std::fs::read(got_dir.join(&n)).unwrap() == std::fs::read(Path::new(expected_dir).join(&n)).unwrap(), "{n} differs from {expected_dir}/{n}");
    }
}

#[test]
fn split_intervals() {
    let d = scratch("split");
    let dict = fx("misc/b37.20.21.dict");
    let five = ["-L", "20:1000000-2000000", "-L", "20:3000000-3100000", "-L", "21:10000000-10300000", "-L", "21:20000000-20000100", "-L", "20:5000000-5000010"];
    let cases: [(&str, Vec<&str>); 6] = [
        ("subdivision", vec!["-L", "20:1000000-2000000", "-L", "21:10000000-10300000", "-L", "20:1999000-2100000", "-scatter", "3"]),
        ("balancing", [&five[..], &["-scatter", "3", "-mode", "BALANCING_WITHOUT_INTERVAL_SUBDIVISION"]].concat()),
        ("overflow", [&five[..], &["-scatter", "3", "-mode", "BALANCING_WITHOUT_INTERVAL_SUBDIVISION_WITH_OVERFLOW"]].concat()),
        ("count", [&five[..], &["-scatter", "2", "-mode", "INTERVAL_COUNT", "-imr", "OVERLAPPING_ONLY", "-ip", "5"]].concat()),
        ("remainder", [&five[..], &["-scatter", "3", "-mode", "INTERVAL_COUNT_WITH_DISTRIBUTED_REMAINDER", "--dont-mix-contigs", "--interval-file-prefix", "part_", "--extension", ".intervals",
                                    "--interval-file-num-digits", "2", "-XL", "20:1500000-1600000"]].concat()),
        ("contigs", vec!["-scatter", "2", "--min-contig-size", "50000000"]),
    ];
    for (name, args) in cases {
        let out = d.join(name);
        let out_s = out.to_string_lossy().to_string();
        run(&[&["SplitIntervals", "-R", &dict, "-O", &out_s, "--quiet"][..], &args[..]].concat());
        same_dir(&out, &fx(&format!("workflow/split/{name}")));
    }
    assert!(run_err(&["SplitIntervals", "-R", &dict, "-O", &p(&d, "zero"), "-scatter", "0"]).contains("scatter-count must be > 0"));
}

#[test]
fn merge_vcfs() {
    let d = scratch("merge");
    let shard = |i: usize| fx(&format!("workflow/merge/shard{i}.vcf"));
    let expected = fx("workflow/merge/expected.vcf");
    // the GATK-jar syntax, as mutect2.wdl writes it
    let out = p(&d, "new.vcf");
    run(&["MergeVcfs", "-I", &shard(3), "-I", &shard(1), "-I", &shard(0), "-I", &shard(2), "-O", &out, "--QUIET", "true"]);
    same_vcf(&out, &expected);
    assert!(idx_body(&format!("{out}.idx")) == idx_body(&format!("{expected}.idx")), "Tribble index of {out}");
    // the picard.jar syntax, as the mitochondria WDL writes it; block-gzipped output with its tabix index; a .list input
    let list = p(&d, "inputs.list");
    std::fs::write(&list, format!("{}\n{}\n", shard(0), shard(2))).unwrap();
    let gz = p(&d, "legacy.vcf.gz");
    run(&["MergeVcfs", &format!("I={}", shard(3)), &format!("I={}", shard(1)), &format!("I={list}"), &format!("O={gz}"), "QUIET=true"]);
    same_vcf(&gz, &expected);
    assert!(Path::new(&format!("{gz}.tbi")).is_file());
    // no index on request
    let plain = p(&d, "noindex.vcf");
    run(&["MergeVcfs", "-I", &shard(1), "-I", &shard(3), "-O", &plain, "--CREATE_INDEX", "false", "--QUIET"]);
    assert!(!Path::new(&format!("{plain}.idx")).exists());
    // samples must agree
    let other = p(&d, "other_samples.vcf");
    std::fs::write(&other, std::fs::read_to_string(shard(0)).unwrap().replace("\tHCC1143_BL", "\tsomeone_else")).unwrap();
    assert!(run_err(&["MergeVcfs", "-I", &shard(1), "-I", &other, "-O", &p(&d, "bad.vcf")]).contains("has sample entries that don't match the other files"));
}

/// `name=expression` lines of a fixture as `--filter-name N --filter-expression E` arguments
fn expressions(file: &str, name_arg: &str, expr_arg: &str) -> Vec<String> {
    std::fs::read_to_string(fx(file)).unwrap().lines().filter(|l| !l.is_empty()).flat_map(|l| { let (n, e) = l.split_once('=').unwrap(); [name_arg.to_string(), n.to_string(), expr_arg.to_string(), e.to_string()] }).collect()
}

#[test]
fn variant_filtration() {
    let d = scratch("vf");
    // the command of the mitochondria pipeline (Filter task of AlignAndCall.wdl)
    let (mito, blacklist) = (fx("workflow/vf/mito.filtered.vcf"), fx("workflow/vf/blacklist.bed"));
    run(&["VariantFiltration", "-V", &mito, "-O", &p(&d, "mito.vcf"), "--apply-allele-specific-filters", "--mask", &blacklist, "--mask-name", "blacklisted_site"]);
    same_vcf(&p(&d, "mito.vcf"), &fx("workflow/vf/mito.blacklist.expected.vcf"));
    assert!(Path::new(&p(&d, "mito.vcf.idx")).is_file());
    run(&["VariantFiltration", "-V", &mito, "-O", &p(&d, "mito2.vcf"), "--apply-allele-specific-filters", "--mask", &blacklist, "--mask-name", "blacklisted_site", "--invalidate-previous-filters", "--mask-extension", "3000"]);
    same_vcf(&p(&d, "mito2.vcf"), &fx("workflow/vf/mito.invalidate.expected.vcf"));

    // 78 site expressions (INFO keys, arithmetic, strings, methods of vc and of a genotype, missing values)
    let shard = fx("workflow/merge/shard1.vcf");
    let site = expressions("workflow/vf/site_expressions.txt", "--filter-name", "--filter-expression");
    let site: Vec<&str> = site.iter().map(String::as_str).collect();
    run(&[&["VariantFiltration", "-V", &shard, "-O", &p(&d, "site.vcf")], &site[..]].concat());
    same_vcf(&p(&d, "site.vcf"), &fx("workflow/vf/site.expected.vcf"));
    run(&[&["VariantFiltration", "-V", &shard, "-O", &p(&d, "site2.vcf.gz"), "--missing-values-evaluate-as-failing", "--invert-filter-expression"], &site[..]].concat());
    same_vcf(&p(&d, "site2.vcf.gz"), &fx("workflow/vf/site.missing_inverted.expected.vcf"));
    assert!(Path::new(&p(&d, "site2.vcf.gz.tbi")).is_file());

    // genotype filters, no-calls with AC / AN / AF recomputed, SNP clusters, a BED mask with extension, -L
    let geno = expressions("workflow/vf/genotype_expressions.txt", "-G-filter-name", "-G-filter");
    let geno: Vec<&str> = geno.iter().map(String::as_str).collect();
    let mask = fx("workflow/vf/mask.bed");
    run(&[&["VariantFiltration", "-V", &shard, "-O", &p(&d, "geno.vcf"), "--set-filtered-genotype-to-no-call", "-window", "50", "-cluster", "2", "--mask", &mask, "--mask-name", "masked", "--mask-extension", "300", "-L", "20"], &geno[..]].concat());
    same_vcf(&p(&d, "geno.vcf"), &fx("workflow/vf/genotype.expected.vcf"));

    // GATK stops on these too
    assert!(run_err(&["VariantFiltration", "-V", &shard, "-O", &p(&d, "e.vcf"), "--filter-name", "x", "--filter-expression", "NALOD < -1"]).contains("NumberFormatException"));
    assert!(run_err(&["VariantFiltration", "-V", &shard, "-O", &p(&d, "e.vcf"), "--filter-name", "x", "--filter-expression", "TLOD > 1e2"]).contains("Invalid expression used"));
    assert!(run_err(&["VariantFiltration", "-V", &shard, "-O", &p(&d, "e.vcf"), "--filter-name", "x", "--filter-expression", "TLOD =~ '1.*'"]).contains("unsupported JEXL"));
    assert!(run_err(&["VariantFiltration", "-V", &shard, "-O", &p(&d, "e.vcf"), "--filter-name", "x"]).contains("Inconsistent number"));
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn left_align_and_trim_variants() {
    let d = scratch("la");
    let reference = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/realism/filter_flag_value_and_vcf_dictionary/mt.fasta").to_string_lossy().to_string();
    // the command of the mitochondria pipeline (SplitMultiAllelicsAndRemoveNonPassSites of AlignAndCall.wdl):
    // Mutect2 records are split with their per-allele INFO / FORMAT values and the filters of AS_FilterStatus
    let mito = fx("workflow/la/mito.initialFiltered.vcf");
    run(&["LeftAlignAndTrimVariants", "-R", &reference, "-V", &mito, "-O", &p(&d, "split.vcf"), "--split-multi-allelics", "--dont-trim-alleles", "--keep-original-ac", "--suppress-reference-path"]);
    same_vcf(&p(&d, "split.vcf"), &fx("workflow/la/mito.split.expected.vcf"));
    // 80 synthetic germline records (indels that are not left-aligned, padded alleles, multi-allelic records,
    // PLs, sample names that are not sorted): left-alignment and trimming, the genotype-subsetting split, limits
    let germline = fx("workflow/la/germline.vcf");
    run(&["LeftAlignAndTrimVariants", "-R", &reference, "-V", &germline, "-O", &p(&d, "g.vcf"), "--suppress-reference-path"]);
    same_vcf(&p(&d, "g.vcf"), &fx("workflow/la/germline.expected.vcf"));
    run(&["LeftAlignAndTrimVariants", "-R", &reference, "-V", &germline, "-O", &p(&d, "gs.vcf"), "--suppress-reference-path", "--split-multi-allelics", "--keep-original-ac"]);
    same_vcf(&p(&d, "gs.vcf"), &fx("workflow/la/germline.split.expected.vcf"));
    run(&["LeftAlignAndTrimVariants", "-R", &reference, "-V", &germline, "-O", &p(&d, "gn.vcf"), "--suppress-reference-path", "--dont-trim-alleles", "--max-leading-bases", "4", "--max-indel-length", "2", "-L", "chrM:1000-5000"]);
    same_vcf(&p(&d, "gn.vcf"), &fx("workflow/la/germline.notrim.expected.vcf"));
    run(&["LeftAlignAndTrimVariants", "-R", &reference, "-V", &germline, "-O", &p(&d, "gs.vcf.gz"), "--suppress-reference-path", "--split-multi-allelics", "--keep-original-ac"]);
    same_vcf(&p(&d, "gs.vcf.gz"), &fx("workflow/la/germline.split.expected.vcf"));
    assert!(Path::new(&p(&d, "gs.vcf.gz.tbi")).is_file());
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn select_variants() {
    let d = scratch("sv");
    // the command of the mitochondria pipeline: the unfiltered records of the split VCF
    run(&["SelectVariants", "-V", &fx("workflow/la/mito.split.expected.vcf"), "-O", &p(&d, "pass.vcf"), "--exclude-filtered"]);
    same_vcf(&p(&d, "pass.vcf"), &fx("workflow/sv/mito.pass.expected.vcf"));
    // samples: AC / AN / AF / DP recomputed, unused alternates removed (PL, GQ, AD follow), alleles trimmed
    let germline = fx("workflow/la/germline.vcf");
    run(&["SelectVariants", "-V", &germline, "-O", &p(&d, "alpha.vcf"), "-sn", "Alpha", "--remove-unused-alternates", "--keep-original-ac", "--keep-original-dp"]);
    same_vcf(&p(&d, "alpha.vcf"), &fx("workflow/sv/germline.alpha.expected.vcf"));
    run(&["SelectVariants", "-V", &germline, "-O", &p(&d, "zed.vcf"), "-xl-sn", "Alpha", "--exclude-non-variants", "-select-genotype", "GQ > 20"]);
    same_vcf(&p(&d, "zed.vcf"), &fx("workflow/sv/germline.zed.expected.vcf"));
    run(&["SelectVariants", "-V", &germline, "-O", &p(&d, "types.vcf"), "-select-type", "INDEL", "-select-type", "MIXED", "--max-indel-size", "3", "-restrict-alleles-to", "MULTIALLELIC", "--set-filtered-gt-to-nocall", "-L", "chrM:100-6000"]);
    same_vcf(&p(&d, "types.vcf"), &fx("workflow/sv/germline.types.expected.vcf"));
    // JEXL, annotations dropped, the random fraction (GATK's generator and seed)
    let shard = fx("workflow/merge/shard1.vcf");
    run(&["SelectVariants", "-V", &shard, "-O", &p(&d, "select.vcf"), "-select", "DP > 300 && ECNT < 5", "-select", "vc.isIndel()", "-sn", "HCC1143", "-DA", "MBQ", "-DGA", "F1R2"]);
    same_vcf(&p(&d, "select.vcf"), &fx("workflow/sv/shard.select.expected.vcf"));
    run(&["SelectVariants", "-V", &shard, "-O", &p(&d, "fraction.vcf.gz"), "-fraction", "0.5", "-invert-select", "-select", "TLOD > 20.5", "-xl-select-type", "INDEL", "-restrict-alleles-to", "BIALLELIC", "--lenient"]);
    same_vcf(&p(&d, "fraction.vcf.gz"), &fx("workflow/sv/shard.fraction.expected.vcf"));
    // GATK stops on an expression that fails (a list value here); VariantFiltration treats it as missing
    assert!(run_err(&["SelectVariants", "-V", &shard, "-O", &p(&d, "e.vcf"), "-select", "TLOD > 20.5"]).contains("Invalid JEXL expression detected for select-0"));
    assert!(run_err(&["SelectVariants", "-V", &shard, "-O", &p(&d, "e.vcf"), "-sn", "nobody"]).contains("not present in the VCF"));
    assert!(run_err(&["SelectVariants", "-V", &shard, "-O", &p(&d, "e.vcf"), "--concordance", "x.vcf"]).contains("not ported"));
    let _ = std::fs::remove_dir_all(&d);
}

/// A lifted VCF with the path of the target reference replaced, as in the expected files.
fn same_lifted(got: &str, expected: &str, reference: &str) {
    let text = std::fs::read_to_string(got).unwrap();
    // File.toURI(): the absolute path, not normalized
    assert!(Path::new(reference).is_absolute() && text.contains(&format!("\n##reference=file:{reference}\n")), "##reference line of {got}");
    let normalized: String = text.lines().map(|l| if l.starts_with("##reference=file:") { "##reference=file:REFERENCE\n".to_string() } else { format!("{l}\n") }).collect();
    let want = std::fs::read_to_string(expected).unwrap();
    if normalized != want {
        let line = normalized.lines().zip(want.lines()).position(|(x, y)| x != y).unwrap_or(normalized.lines().count().min(want.lines().count()));
        panic!("{got} differs from {expected} at line {}:\n got      {:?}\n expected {:?}", line + 1, normalized.lines().nth(line), want.lines().nth(line));
    }
}

fn same_bytes(got: &str, expected: &str) {
    assert!(std::fs::read(got).unwrap() == std::fs::read(expected).unwrap(), "{got} differs from {expected}");
}

#[test]
fn liftover_vcf() {
    let d = scratch("lift");
    // the mitochondria pipeline: calls on the reference shifted by 8000 bases back to chrM (legacy Picard syntax)
    let mt = format!("{}/tests/data/realism/filter_flag_value_and_vcf_dictionary/mt.fasta", env!("CARGO_MANIFEST_DIR"));
    let arg = |k: &str, v: &str| format!("{k}={v}");
    run(&["LiftoverVcf", &arg("I", &fx("workflow/lift/shifted.vcf")), &arg("O", &p(&d, "back.vcf")), &arg("R", &mt), &arg("CHAIN", &fx("workflow/lift/shift_back.chain")), &arg("REJECT", &p(&d, "back.rejected.vcf"))]);
    same_lifted(&p(&d, "back.vcf"), &fx("workflow/lift/shifted_back.expected.vcf"), &mt);
    same_bytes(&p(&d, "back.rejected.vcf"), &fx("workflow/lift/shifted_back.rejected.expected.vcf"));
    assert!(Path::new(&p(&d, "back.vcf.idx")).is_file());
    // two chains with gaps, one to the reverse strand: reverse complement, left alignment, REF/ALT swaps, the
    // four reasons for a rejection, records sorted by the target dictionary
    let (tgt, chain, synthetic) = (fx("workflow/lift/tgt.fasta"), fx("workflow/lift/to_tgt.chain"), fx("workflow/lift/synthetic.vcf"));
    run(&["LiftoverVcf", "-I", &synthetic, "-O", &p(&d, "recover.vcf"), "-R", &tgt, "-C", &chain, "--REJECT", &p(&d, "recover.rejected.vcf"), "--RECOVER_SWAPPED_REF_ALT", "true", "--WRITE_ORIGINAL_POSITION", "true", "--WRITE_ORIGINAL_ALLELES", "true"]);
    same_lifted(&p(&d, "recover.vcf"), &fx("workflow/lift/synthetic.recover.expected.vcf"), &tgt);
    same_bytes(&p(&d, "recover.rejected.vcf"), &fx("workflow/lift/synthetic.recover.rejected.expected.vcf"));
    run(&["LiftoverVcf", &arg("I", &synthetic), &arg("O", &p(&d, "unsorted.vcf")), &arg("R", &tgt), &arg("C", &chain), &arg("REJECT", &p(&d, "unsorted.rejected.vcf")), "LIFTOVER_MIN_MATCH=0.5", "DISABLE_SORT=true", "TAGS_TO_REVERSE=null", "TAGS_TO_DROP=DP"]);
    same_lifted(&p(&d, "unsorted.vcf"), &fx("workflow/lift/synthetic.unsorted.expected.vcf"), &tgt);
    same_bytes(&p(&d, "unsorted.rejected.vcf"), &fx("workflow/lift/synthetic.unsorted.rejected.expected.vcf"));
    assert!(!Path::new(&p(&d, "unsorted.vcf.idx")).exists());
    // Picard fails on WRITE_ORIGINAL_ALLELES without WRITE_ORIGINAL_POSITION (no header line for the attribute)
    assert!(run_err(&["LiftoverVcf", &arg("I", &synthetic), &arg("O", &p(&d, "e.vcf")), &arg("R", &tgt), &arg("C", &chain), &arg("REJECT", &p(&d, "e.rejected.vcf")), "WRITE_ORIGINAL_ALLELES=true"]).contains("Key OriginalAlleles found in VariantContext field INFO"));
    let _ = std::fs::remove_dir_all(&d);
}

/// The uncompressed stream of two BAMs is the same: header text, sequences and every byte of every record (the
/// compressed blocks differ with the deflate implementation).
fn same_bam(got: &str, expected: &str) {
    let (a, b) = (m2_tools::vcf_index::read_bgzf(Path::new(got)).unwrap(), m2_tools::vcf_index::read_bgzf(Path::new(expected)).unwrap());
    assert!(a == b, "{got} differs from {expected} ({} and {} bytes uncompressed)", a.len(), b.len());
}

#[test]
fn bamout_merge_tools() {
    // MergeBamOuts of mutect2.wdl: GatherBamFiles, SortSam, BuildBamIndex
    let d = scratch("bam");
    let (s0, s2) = (fx("workflow/bam/shard0.bam"), fx("workflow/bam/shard2.bam"));
    run(&["GatherBamFiles", "-I", &s2, "-I", &s0, "-O", &p(&d, "unsorted.out.bam"), "-R", "ref.fasta"]);
    same_bam(&p(&d, "unsorted.out.bam"), &fx("workflow/bam/gathered.expected.bam"));
    run(&["SortSam", "-I", &p(&d, "unsorted.out.bam"), "-O", &p(&d, "bamout.bam"), "--SORT_ORDER", "coordinate", "-VALIDATION_STRINGENCY", "LENIENT"]);
    same_bam(&p(&d, "bamout.bam"), &fx("workflow/bam/sorted.expected.bam"));
    // the index of the same file is the same bytes
    run(&["BuildBamIndex", "-I", &fx("workflow/bam/sorted.expected.bam"), "-O", &p(&d, "picard.bai"), "-VALIDATION_STRINGENCY", "LENIENT"]);
    same_bytes(&p(&d, "picard.bai"), &fx("workflow/bam/sorted.expected.bai"));
    // SortSam CREATE_INDEX writes the index BuildBamIndex writes for its output
    run(&["SortSam", &format!("I={s0}"), &format!("O={}", p(&d, "indexed.bam")), "SO=coordinate", "CREATE_INDEX=true", "CREATE_MD5_FILE=true"]);
    run(&["BuildBamIndex", &format!("I={}", p(&d, "indexed.bam")), &format!("O={}", p(&d, "again.bai"))]);
    same_bytes(&p(&d, "indexed.bai"), &p(&d, "again.bai"));
    assert!(Path::new(&p(&d, "indexed.bam.md5")).is_file());
    run(&["SortSam", &format!("I={s0}"), &format!("O={}", p(&d, "queryname.bam")), "SO=queryname"]);
    same_bam(&p(&d, "queryname.bam"), &fx("workflow/bam/queryname.expected.bam"));
    assert!(run_err(&["BuildBamIndex", &format!("I={}", p(&d, "queryname.bam")), &format!("O={}", p(&d, "e.bai"))]).contains("Input bam file must be sorted by coordinate"));
    assert!(run_err(&["SortSam", "I=x.sam", "O=y.bam", "SO=coordinate"]).contains("only BAM files are ported"));
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn get_sample_name() {
    let d = scratch("gsn");
    run(&["GetSampleName", "-R", "ref.fasta", "-I", &fx("workflow/bam/shard0.bam"), "-O", &p(&d, "names.txt"), "-encode"]);
    same_bytes(&p(&d, "names.txt"), &fx("workflow/bam/sample_names.expected.txt"));
    let _ = std::fs::remove_dir_all(&d);
}

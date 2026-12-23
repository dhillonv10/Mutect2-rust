//! Drives `call_mutations` from a region dump of the real GATK (see `tests/data/java/README.txt`) and writes
//! the VCF (+ `.stats` if `--callable N` is given).
//!
//! usage: dump_to_vcf --dump D.txt --reference R.fasta --out out.vcf [--normal SAMPLE ...] [--recompute]
//!                    [--germline-resource G.vcf] [--panel-of-normals P.vcf] [--callable N] [--assembly AS]
//!                    [--tumor-lod-to-emit X] [--normal-lod X] [--max-mnp-distance N] [--minimum-allele-fraction X]
//!                    [--af-of-alleles-not-in-resource X] [--informative-read-overlap-margin N]
//!                    [--phred-scaled-global-read-mismapping-rate N] [--genotype-germline-sites]
//!                    [--subset-out F.txt [--subset-every N] [--subset-max-bytes B]]   (fixture mode: writes the dump
//!                    text of every N-th calling region plus an `X` line with its reference bases; --out then holds
//!                    only the calls of those regions)
//!
//! Without `--recompute` the dumped likelihood matrices are fed directly; with it they are recomputed by
//! `m2_likelihood::compute_read_likelihoods` from the dumped haplotypes and reads.

#[path = "../tests/common/mod.rs"]
mod common;

use m2_core::reference::Reference;
use m2_genotype::*;
use m2_likelihood::LikelihoodParams;
use std::io::Write;
use std::sync::Arc;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut dump = None;
    let mut reference = None;
    let mut out = None;
    let mut normals: Vec<String> = Vec::new();
    let mut recompute = false;
    let mut germline = None;
    let mut pon = None;
    let mut callable: Option<u64> = None;
    let mut assembly: Option<String> = None;
    let mut subset_out = None;
    let mut params = GenotypingParams::default();
    let mut subset_max_bytes = usize::MAX;
    let mut subset_every = 1usize;
    let mut subset_nondefault_popaf = false;
    let mut subset_written = 0usize;
    let mut n_called_regions = 0usize;
    let mut i = 0;
    while i < args.len() {
        let flag = args[i].clone();
        let mut next = || { i += 1; args[i].clone() };
        match flag.as_str() {
            "--dump" => dump = Some(next()),
            "--reference" => reference = Some(next()),
            "--out" => out = Some(next()),
            "--normal" => normals.push(next()),
            "--recompute" => recompute = true,
            "--germline-resource" => germline = Some(next()),
            "--panel-of-normals" => pon = Some(next()),
            "--callable" => callable = Some(next().parse().unwrap()),
            "--assembly" => assembly = Some(next()),
            "--subset-out" => subset_out = Some(next()),
            "--subset-max-bytes" => subset_max_bytes = next().parse().unwrap(),
            "--subset-every" => subset_every = next().parse().unwrap(),
            "--subset-nondefault-popaf" => subset_nondefault_popaf = true,
            "--tumor-lod-to-emit" => params.emission_log10_odds = next().parse().unwrap(),
            "--normal-lod" => params.normal_log10_odds = next().parse().unwrap(),
            "--max-mnp-distance" => params.max_mnp_distance = next().parse().unwrap(),
            "--minimum-allele-fraction" => params.min_af = next().parse().unwrap(),
            "--af-of-alleles-not-in-resource" => params.af_of_alleles_not_in_germline_resource = next().parse().unwrap(),
            "--informative-read-overlap-margin" => params.informative_read_overlap_margin = next().parse().unwrap(),
            "--phred-scaled-global-read-mismapping-rate" => params.phred_scaled_global_read_mismapping_rate = next().parse().unwrap(),
            "--genotype-germline-sites" => params.genotype_germline_sites = true,
            other => panic!("unknown argument {other}"),
        }
        i += 1;
    }
    let mut reference = Reference::open(reference.expect("--reference")).expect("reference");
    let regions = common::parse_dump(std::path::Path::new(&dump.expect("--dump")));
    let out = out.expect("--out");
    let samples = regions.first().map(|r| r.sample_names.clone()).unwrap_or_default();
    let mut ctx = GenotypingContext::new(reference.dict().clone(), samples, &normals, params);
    if let Some(g) = germline {
        let sites = VcfSites::open(g, &ctx.seq_dict).expect("germline resource");
        ctx = ctx.with_germline_resource(Arc::new(sites));
    }
    if let Some(p) = pon {
        let sites = VcfSites::open(p, &ctx.seq_dict).expect("panel of normals");
        ctx = ctx.with_panel_of_normals(Arc::new(sites));
    }
    let assemblies: Option<Vec<Option<String>>> = assembly.map(|a| vec![Some(a); ctx.seq_dict.names.len()]);
    let mut writer = VcfWriter::new(std::io::BufWriter::new(std::fs::File::create(&out).unwrap()), &ctx, assemblies.as_deref(), &[]).unwrap();
    let mut subset = subset_out.map(|p| std::io::BufWriter::new(std::fs::File::create(p).unwrap()));
    let lparams = LikelihoodParams::default();
    let t = std::time::Instant::now();
    let mut n_calls = 0;
    for r in &regions {
        let contig = reference.contig(r.padded_ref_loc.tid).unwrap();
        let full_ref = &contig[(r.padded_ref_loc.start - 1) as usize..r.padded_ref_loc.end as usize];
        let lk = if recompute {
            m2_likelihood::compute_read_likelihoods(&r.haplotypes, r.ref_hap_index, r.padded_ref_loc, r.all_reads(), r.n_samples, &lparams)
        } else {
            r.likelihoods()
        };
        let calls = call_mutations(lk, r.padded_ref_loc, full_ref, r.genotyping_span, r.ref_context_window, &contig, &ctx);
        if let Some(s) = subset.as_mut() {
            // fixture mode: keep every n-th calling region (with the reference bases it needs) and only its calls
            if calls.is_empty() { continue; }
            let default_popaf = -ctx.default_allele_frequency().log10();
            if subset_nondefault_popaf && !calls.iter().any(|c| matches!(c.info.get("POPAF"), Some(Value::Doubles(v)) if v.iter().any(|&x| x != default_popaf))) { continue; }
            n_called_regions += 1;
            if n_called_regions % subset_every != 0 || subset_written + r.text.len() > subset_max_bytes { continue; }
            let lo = r.padded_ref_loc.start.min(r.ref_context_window.start);
            let hi = r.padded_ref_loc.end.max(r.ref_context_window.end);
            let (first, rest) = r.text.split_once('\n').unwrap();
            let x = format!("{first}\nX {lo} {}\n{rest}", String::from_utf8_lossy(&contig[(lo - 1) as usize..hi as usize]));
            subset_written += x.len();
            s.write_all(x.as_bytes()).unwrap();
        }
        n_calls += calls.len();
        writer.write_records(&calls).unwrap();
    }
    writer.finish().unwrap();
    if let Some(c) = callable {
        write_stats(format!("{out}.stats"), c).unwrap();
    }
    eprintln!("{} regions, {} calls, {:.2}s", regions.len(), n_calls, t.elapsed().as_secs_f64());
}

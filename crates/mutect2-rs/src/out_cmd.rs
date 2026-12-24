//! [tools] Output plumbing of the caller and of FilterMutectCalls: block-gzipped VCF output with its tabix index,
//! `--create-output-variant-index`, `--create-output-variant-md5`, `--create-output-bam-md5`,
//! `--sites-only-vcf-output`, `--max-variants-per-shard`, and the `assembly=` attribute of the `##contig` lines.
//!
//! The four arguments are read straight from the command line (the argument tables only have to accept them).

use std::io::Write;
use std::path::Path;

type Res<T> = Result<T, Box<dyn std::error::Error>>;

#[derive(Clone, Copy, Debug)]
pub struct OutOpts {
    pub sites_only: bool,
    pub variant_index: bool,
    pub variant_md5: bool,
    pub bam_md5: bool,
    /// `--max-variants-per-shard` (0 = one output file)
    pub max_variants_per_shard: usize,
    /// `--add-output-vcf-command-line` (default true): write the command-line header line
    pub vcf_command_line: bool,
}

fn parse_bool(v: &str) -> Option<bool> {
    match v.to_ascii_lowercase().as_str() {
        "true" | "t" => Some(true),
        "false" | "f" => Some(false),
        _ => None,
    }
}

impl OutOpts {
    /// GATK defaults: index on, the rest off. A flag takes an optional true/false (also as `--flag=value`).
    pub fn from_args(argv: &[String]) -> OutOpts {
        let mut o = OutOpts { sites_only: false, variant_index: true, variant_md5: false, bam_md5: false, max_variants_per_shard: 0, vcf_command_line: true };
        let mut i = 0;
        while i < argv.len() {
            let (name, inline) = match argv[i].split_once('=') {
                Some((n, v)) if n.starts_with('-') => (n, Some(v)),
                _ => (argv[i].as_str(), None),
            };
            if name == "--max-variants-per-shard" {
                let v = match inline { Some(v) => Some(v.to_string()), None => { i += 1; argv.get(i).cloned() } };
                o.max_variants_per_shard = v.and_then(|v| v.parse().ok()).unwrap_or(0);
                i += 1;
                continue;
            }
            let slot = match name {
                "--sites-only-vcf-output" => Some(&mut o.sites_only),
                "--create-output-variant-index" | "-OVI" => Some(&mut o.variant_index),
                "--create-output-variant-md5" | "-OVM" => Some(&mut o.variant_md5),
                "--create-output-bam-md5" | "-OBM" => Some(&mut o.bam_md5),
                "--add-output-vcf-command-line" => Some(&mut o.vcf_command_line),
                _ => None,
            };
            if let Some(slot) = slot {
                *slot = match inline.and_then(parse_bool) {
                    Some(b) => b,
                    None => match argv.get(i + 1).and_then(|v| parse_bool(v)) {
                        Some(b) if inline.is_none() => {
                            i += 1;
                            b
                        }
                        _ => true,
                    },
                };
            }
            i += 1;
        }
        o
    }

    pub fn from_env() -> OutOpts {
        Self::from_args(&crate::argv::args().collect::<Vec<_>>())
    }

    /// The VCF output stream (`.gz`: block-gzipped).
    pub fn create_vcf(&self, path: &str) -> std::io::Result<Box<dyn Write + Send>> {
        m2_tools::vcf_index::create_vcf(Path::new(path), self.sites_only)
    }

    /// After the VCF is closed: index and md5. `dict`: the tool's best available sequence dictionary (stored in the
    /// Tribble index of an uncompressed VCF) where it is not that of the `##contig` lines; `fallback_dict`: one to
    /// use if the VCF has no `##contig` lines.
    pub fn finish_vcf_with_dict(&self, path: &str, dict: Option<&[(String, i64)]>, fallback_dict: Option<&[(String, i64)]>) -> Res<()> {
        if self.max_variants_per_shard > 0 { return self.shard_vcf(path); }
        m2_tools::vcf_index::finish_vcf_output_with_dict(Path::new(path), self.variant_index, self.variant_md5, dict, fallback_dict).map_err(|e| e.to_string().into())
    }

    /// `ShardingVCFWriter`: the finished VCF is rewritten as `<base>.shard_NNNNN.vcf.gz` files (block-gzipped, each
    /// with the header and at most `--max-variants-per-shard` records; index and md5 as for a single output), where
    /// `<base>` is the output path without `.vcf` / `.vcf.gz` / `.bcf`. The unsharded file does not remain.
    fn shard_vcf(&self, path: &str) -> Res<()> {
        use std::io::BufRead;
        let base = [".vcf.gz", ".vcf", ".bcf"].iter().find_map(|e| path.strip_suffix(e)).unwrap_or(path);
        let (mut header, mut shard, mut n, mut w): (Vec<String>, usize, usize, Option<Box<dyn Write + Send>>) = (Vec::new(), 0, 0, None);
        let name = |i: usize| format!("{base}.shard_{i:05}.vcf.gz");
        let open = |i: usize, header: &[String]| -> Res<Box<dyn Write + Send>> {
            let mut w = m2_tools::vcf_index::create_vcf(Path::new(&name(i)), false)?;
            for h in header { writeln!(w, "{h}")?; }
            Ok(w)
        };
        let close = |i: usize, w: Option<Box<dyn Write + Send>>| -> Res<()> {
            if let Some(mut w) = w { w.flush()?; drop(w); m2_tools::vcf_index::finish_vcf_output(Path::new(&name(i)), self.variant_index, self.variant_md5).map_err(|e| e.to_string())?; }
            Ok(())
        };
        for line in m2_tools::vcfio::open_text(Path::new(path)).map_err(|e| e.to_string())?.lines() {
            let line = line?;
            if line.starts_with('#') { header.push(line); continue; }
            if w.is_none() { w = Some(open(shard, &header)?); }
            if n + 1 > self.max_variants_per_shard {
                close(shard, w.take())?;
                shard += 1;
                n = 0;
                w = Some(open(shard, &header)?);
            }
            writeln!(w.as_mut().unwrap(), "{line}")?;
            n += 1;
        }
        if w.is_none() { w = Some(open(shard, &header)?); }
        close(shard, w.take())?;
        std::fs::remove_file(path)?;
        Ok(())
    }

    /// After the `--bam-output` file is closed: md5.
    pub fn finish_bam(&self, path: Option<&String>) -> Res<()> {
        if let (true, Some(p)) = (self.bam_md5, path) {
            m2_tools::vcf_index::write_md5(Path::new(p)).map_err(|e| e.to_string())?;
        }
        Ok(())
    }
}

/// `GATKTool.getBestAvailableSequenceDictionary()` of a tool with a reference: `--sequence-dictionary` (a `.dict`),
/// else the reference's dictionary (`.fai`). `None` if neither can be read.
pub fn best_available_dictionary(sequence_dictionary: Option<&str>, reference: Option<&str>) -> Option<Vec<(String, i64)>> {
    if let Some(path) = sequence_dictionary {
        let text = std::fs::read_to_string(path).ok()?;
        let d: Vec<(String, i64)> = text.lines().filter(|l| l.starts_with("@SQ")).filter_map(|l| {
            let name = l.split('\t').find_map(|f| f.strip_prefix("SN:"))?;
            let len = l.split('\t').find_map(|f| f.strip_prefix("LN:"))?.parse().ok()?;
            Some((name.to_string(), len))
        }).collect();
        return (!d.is_empty()).then_some(d);
    }
    let r = m2_active::reference::Reference::open(reference?).ok()?;
    let d = r.dict();
    Some(d.names.iter().cloned().zip(d.lengths.iter().copied()).collect())
}

/// `assembly=` of the `##contig` lines: the `AS` tags of the `@SQ` lines of the inputs.
pub fn contig_assemblies(bams: &[String], contig_names: &[String]) -> Option<Vec<Option<String>>> {
    let texts = m2_bamout::header::read_header_texts(bams).ok()?;
    m2_tools::vcf_index::contig_assemblies(&texts, contig_names)
}

/// FilterMutectCalls `--sites-only-vcf-output`: rewrites a finished VCF without its genotype columns.
pub fn make_sites_only(path: &str) -> Res<()> {
    let tmp = format!("{path}.with-genotypes.tmp");
    std::fs::rename(path, &tmp)?;
    {
        let mut r = m2_tools::vcfio::open_text(Path::new(&tmp)).map_err(|e| e.to_string())?;
        let mut w = m2_tools::vcf_index::create_vcf(Path::new(path), true)?;
        std::io::copy(&mut r, &mut w)?;
        w.flush()?;
    }
    std::fs::remove_file(&tmp)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flags() {
        let p = |s: &str| OutOpts::from_args(&s.split_whitespace().map(str::to_string).collect::<Vec<_>>());
        let o = p("-R x -O y.vcf");
        assert!(!o.sites_only && o.variant_index && !o.variant_md5 && !o.bam_md5);
        let o = p("--sites-only-vcf-output -OVI false --create-output-variant-md5 true -OBM");
        assert!(o.sites_only && !o.variant_index && o.variant_md5 && o.bam_md5);
        let o = p("--create-output-variant-index=false --sites-only-vcf-output -I a.bam");
        assert!(o.sites_only && !o.variant_index && o.max_variants_per_shard == 0);
        assert_eq!(p("--max-variants-per-shard 10 -OVM").max_variants_per_shard, 10);
        assert_eq!(p("--max-variants-per-shard=7").max_variants_per_shard, 7);
        assert!(p("-O x").vcf_command_line && !p("--add-output-vcf-command-line false").vcf_command_line);
    }
}

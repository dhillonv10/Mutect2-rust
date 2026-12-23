//! [tools] Output plumbing of the caller and of FilterMutectCalls: block-gzipped VCF output with its tabix index,
//! `--create-output-variant-index`, `--create-output-variant-md5`, `--create-output-bam-md5`,
//! `--sites-only-vcf-output`, and the `assembly=` attribute of the `##contig` lines.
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
        let mut o = OutOpts { sites_only: false, variant_index: true, variant_md5: false, bam_md5: false };
        let mut i = 0;
        while i < argv.len() {
            let (name, inline) = match argv[i].split_once('=') {
                Some((n, v)) if n.starts_with('-') => (n, Some(v)),
                _ => (argv[i].as_str(), None),
            };
            let slot = match name {
                "--sites-only-vcf-output" => Some(&mut o.sites_only),
                "--create-output-variant-index" | "-OVI" => Some(&mut o.variant_index),
                "--create-output-variant-md5" | "-OVM" => Some(&mut o.variant_md5),
                "--create-output-bam-md5" | "-OBM" => Some(&mut o.bam_md5),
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
        Self::from_args(&std::env::args().collect::<Vec<_>>())
    }

    /// The VCF output stream (`.gz`: block-gzipped).
    pub fn create_vcf(&self, path: &str) -> std::io::Result<Box<dyn Write + Send>> {
        m2_tools::vcf_index::create_vcf(Path::new(path), self.sites_only)
    }

    /// After the VCF is closed: index and md5.
    pub fn finish_vcf(&self, path: &str) -> Res<()> {
        m2_tools::vcf_index::finish_vcf_output(Path::new(path), self.variant_index, self.variant_md5).map_err(|e| e.to_string().into())
    }

    /// After the `--bam-output` file is closed: md5.
    pub fn finish_bam(&self, path: Option<&String>) -> Res<()> {
        if let (true, Some(p)) = (self.bam_md5, path) {
            m2_tools::vcf_index::write_md5(Path::new(p)).map_err(|e| e.to_string())?;
        }
        Ok(())
    }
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
        assert!(o.sites_only && !o.variant_index);
    }
}

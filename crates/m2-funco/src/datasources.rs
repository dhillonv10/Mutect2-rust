//! `DataSourceUtils`: the data sources of a `--data-sources-path` directory for one reference version, and the
//! funcotation factories made from their config files.

use crate::funcotation::{Funcotation, GencodeFuncotation};
use crate::gencode::{GencodeFactory, Mode, RefCtx};
use crate::props::Properties;
use crate::variant::Var;
use crate::vcfds::VcfFactory;
use crate::xsv::{KeyType, LocatableXsv, SimpleXsv};
use crate::{FErr, FRes};
use std::collections::HashSet;
use std::path::{Path, PathBuf};

fn user(m: String) -> FErr {
    FErr::Fatal(format!("A USER ERROR has occurred: {m}"))
}

/// `FuncotatorUtils.convertB37ContigToHg19Contig`
pub fn b37_to_hg19(contig: &str) -> String {
    match contig {
        "X" | "Y" => format!("chr{contig}"),
        "MT" => "chrM".to_string(),
        c if c.parse::<u32>().is_ok_and(|n| (1..=22).contains(&n)) && !c.starts_with('0') => format!("chr{c}"),
        c => c.to_string(),
    }
}

/// `FuncotatorUtils.convertHG19ContigToB37Contig`
pub fn hg19_to_b37(contig: &str) -> String {
    match contig {
        "chrM" => "MT".to_string(),
        c => match c.strip_prefix("chr") {
            Some(rest) if b37_to_hg19(rest) == c => rest.to_string(),
            _ => c.to_string(),
        },
    }
}

/// `FuncotatorUtils.isSequenceDictionaryUsingB37Reference`: every contig of b37 is in the dictionary with the same
/// length (and MD5, when the dictionary has one). `dict`: (name, length, md5).
pub fn is_b37(dict: &[(String, i64, Option<String>)]) -> bool {
    !dict.is_empty()
        && include_str!("b37_dict.tsv").lines().all(|l| {
            let mut f = l.split('\t');
            let (name, len, md5) = (f.next().unwrap_or(""), f.next().and_then(|x| x.parse::<i64>().ok()).unwrap_or(0), f.next().unwrap_or(""));
            dict.iter().find(|d| d.0 == name).is_some_and(|d| d.1 == len && d.2.as_deref().is_none_or(|m| m == md5))
        })
}

pub enum Factory {
    Gencode(Box<GencodeFactory>),
    Vcf(VcfFactory),
    Simple(SimpleXsv),
    Locatable(LocatableXsv),
    Cosmic(Box<crate::cosmic::CosmicFactory>),
}

impl Factory {
    pub fn is_gencode(&self) -> bool {
        matches!(self, Factory::Gencode(_))
    }

    pub fn name(&self) -> &str {
        match self {
            Factory::Gencode(g) => &g.name,
            Factory::Vcf(f) => &f.name,
            Factory::Simple(f) => &f.name,
            Factory::Locatable(f) => &f.name,
            Factory::Cosmic(f) => &f.name,
        }
    }

    pub fn info_string(&self) -> String {
        match self {
            Factory::Gencode(g) => g.info_string(),
            Factory::Vcf(f) => format!("{} {}", f.name, f.version),
            Factory::Simple(f) => format!("{} {}", f.name, f.version),
            Factory::Locatable(f) => format!("{} {}", f.name, f.version),
            Factory::Cosmic(f) => format!("{} {}", f.name, f.version),
        }
    }

    pub fn supported_fields(&self) -> Vec<String> {
        match self {
            Factory::Gencode(g) => g.supported_fields(),
            Factory::Vcf(f) => f.supported_fields(),
            Factory::Simple(f) => f.supported_fields(),
            Factory::Locatable(f) => f.supported_fields(),
            Factory::Cosmic(f) => f.supported_fields(),
        }
    }

    /// `initializeAnnotationOverrides`: the overrides for fields this factory has.
    pub fn set_overrides(&mut self, overrides: &[(String, String)]) {
        let fields = self.supported_fields();
        let mut mine: Vec<(String, String)> = Vec::new();
        for (k, v) in overrides {
            if fields.contains(k) {
                match mine.iter_mut().find(|(n, _)| n == k) {
                    Some(e) => e.1 = v.clone(),
                    None => mine.push((k.clone(), v.clone())),
                }
            }
        }
        match self {
            Factory::Gencode(g) => g.overrides = mine,
            Factory::Vcf(f) => f.overrides = mine,
            Factory::Simple(f) => f.overrides = mine,
            Factory::Locatable(f) => f.overrides = mine,
            Factory::Cosmic(f) => f.overrides = mine,
        }
    }

    pub fn create_gencode(&mut self, v: &Var, reference: &mut RefCtx) -> FRes<Vec<GencodeFuncotation>> {
        match self {
            Factory::Gencode(g) => g.create_funcotations(v, reference),
            _ => Ok(Vec::new()),
        }
    }

    /// `createFuncotations(variant, reference, features, gencodeFuncotations)` of a factory that is not GENCODE.
    pub fn create(&mut self, v: &Var, gencode: &[&GencodeFuncotation]) -> FRes<Vec<Funcotation>> {
        match self {
            Factory::Gencode(_) => Ok(Vec::new()),
            Factory::Vcf(f) => f.create_funcotations(v),
            Factory::Simple(f) => f.create_funcotations(v, gencode),
            Factory::Locatable(f) => f.create_funcotations(v),
            Factory::Cosmic(f) => f.create_funcotations(v, gencode),
        }
    }
}

pub struct FactoryArgs {
    pub mode: Mode,
    pub user_transcripts: HashSet<String>,
    pub five_prime_flank: i64,
    pub three_prime_flank: i64,
    pub splice_site_window: i64,
    pub prefer_mane: bool,
    /// `--custom-variant-classification-order`: the severities that replace the default ones
    pub severities: Vec<(crate::funcotation::Vc, i32)>,
    pub overrides: Vec<(String, String)>,
}

fn dirs_of(p: &Path) -> FRes<Vec<PathBuf>> {
    let mut v: Vec<PathBuf> = std::fs::read_dir(p).map_err(|e| FErr::Fatal(format!("Unable to read contents of: {}: {e}", p.display())))?.filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.is_dir()).collect();
    v.sort();
    Ok(v)
}

/// `resolveFilePathStringFromKnownPath`: a relative path is relative to the directory of the config file.
fn resolve(file: &str, config: &Path) -> PathBuf {
    let raw = file.strip_prefix("file://").unwrap_or(file);
    let p = Path::new(raw);
    if p.is_absolute() {
        p.to_path_buf()
    } else {
        config.parent().unwrap_or(Path::new(".")).join(p)
    }
}

/// `logDataSourcesInfo`: the version check of `MANIFEST.txt`. GATK reads the groups of
/// `Version:\s+(\d+)\.(\d+)\.hg(\d+)\.(\d\d\d\d)(\d\d)(\d\d)(.*)` as major, minor, year, month, day: the
/// reference number is its year and the year its month, so the date is never valid and its exception only
/// logs a warning. What is left of the check is the range of the major and minor numbers (1.6 to 1.8); a
/// manifest with a version line of the older format is not checked at all.
fn manifest_version_check(top: &Path) -> FRes<()> {
    let Ok(text) = std::fs::read_to_string(top.join("MANIFEST.txt")) else { return Ok(()) };
    for line in text.lines() {
        let Some(rest) = line.strip_prefix("Version:") else { continue };
        let t = rest.trim_start_matches([' ', '\t', '\n', '\u{b}', '\u{c}', '\r']);
        if t.len() == rest.len() {
            continue;
        }
        let digits = |s: &str| s.bytes().take_while(|b| b.is_ascii_digit()).count();
        let parsed = (|| {
            let a = digits(t);
            let r1 = t[a..].strip_prefix('.')?;
            let b = digits(r1);
            let r2 = r1[b..].strip_prefix(".hg")?;
            let c = digits(r2);
            let r3 = r2[c..].strip_prefix('.')?;
            if a == 0 || b == 0 || c == 0 || digits(r3) < 8 {
                return None;
            }
            Some((&t[..a], &r1[..b], &r2[..c], &r3[..4], &r3[4..6], &r3[6..8]))
        })();
        // the first line that matches is the version; a line that does not match is skipped with a warning
        let Some((major, minor, year, month, day, decorator)) = parsed else { continue };
        let (Ok(major), Ok(minor), Ok(year), Ok(month), Ok(day)) = (major.parse::<i32>(), minor.parse::<i32>(), year.parse::<i32>(), month.parse::<i32>(), day.parse::<i32>()) else { return Ok(()) };
        let mut ok = major == 1 && (6..=8).contains(&minor);
        if ok {
            let leap = year % 4 == 0 && (year % 100 != 0 || year % 400 == 0);
            let days = [31, if leap { 29 } else { 28 }, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31];
            if !(1..=12).contains(&month) || day < 1 || day > days[(month - 1) as usize] {
                // java.time.DateTimeException, caught and logged
                return Ok(());
            }
            ok = (year, month, day) >= (2019, 1, 24) && (year, month, day) <= (2023, 9, 8);
        }
        if !ok {
            return Err(user(format!(
                "ERROR: Given data source path is too old or too new!  \n       Minimum required version is: v1.6.20190124\n       Maximum allowed version is:  v1.8.hg38.20230908\n       Yours:                       {major}.{minor}.{year}{month}{day}{decorator}\n       You must download a compatible version of the data sources from the Broad Institute FTP site: ftp://gsapubftp-anonymous@ftp.broadinstitute.org/bundle/funcotator/\n       or the Broad Institute Google Bucket: gs://broad-public-datasets/funcotator/\n"
            )));
        }
        return Ok(());
    }
    Ok(())
}

/// `getAndValidateDataSourcesFromPaths` and `createDataSourceFuncotationFactoriesForDataSources`; the factories are
/// in the order of `datasourceComparator`.
pub fn load(ref_version: &str, directories: &[String], a: &FactoryArgs) -> FRes<Vec<Factory>> {
    let mut configs: Vec<(PathBuf, Properties)> = Vec::new();
    let mut names: Vec<String> = Vec::new();
    let mut has_gencode = false;
    for d in directories {
        let top = Path::new(d);
        if d.ends_with(".tar.gz") || d.ends_with(".tgz") || d.starts_with("gs://") {
            return Err(FErr::Fatal(format!("data sources path {d}: only an unpacked local directory is ported")));
        }
        if !top.is_dir() {
            return Err(user(format!("ERROR: Given data source path is not a valid directory: {}", m2_tools::tribble_index::java_file_uri(top))));
        }
        manifest_version_check(top)?;
        for source in dirs_of(top)? {
            let dir = source.join(ref_version);
            if !dir.is_dir() {
                continue;
            }
            let mut found: Vec<PathBuf> = std::fs::read_dir(&dir)?.filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.is_file() && p.extension().is_some_and(|x| x == "config")).collect();
            found.sort();
            if found.len() > 1 {
                return Err(user(format!("ERROR: Directory contains more than one config file: {}", m2_tools::tribble_index::java_file_uri(&dir))));
            }
            let Some(config) = found.pop() else { return Err(user(format!("ERROR: Directory does not contain a config file: {}", m2_tools::tribble_index::java_file_uri(&dir)))) };
            let props = Properties::load(&config).map_err(|e| user(format!("Unable to read config file: {}: {e}", config.display())))?;
            let uri = m2_tools::tribble_index::java_file_uri(&config);
            // assertConfigFilePropertiesAreValid
            let need = |k: &str| -> FRes<&str> { props.get(k).ok_or_else(|| user(format!("Bad input: Config file for datasource ({uri}) does not contain required key: \"{k}\""))) };
            for k in ["name", "version", "src_file", "origin_location", "preprocessing_script", "type"] {
                need(k)?;
            }
            let kind = need("type")?.to_lowercase();
            let path_ok = |k: &str| -> FRes<()> {
                let p = resolve(need(k)?, &config);
                if !p.exists() {
                    return Err(user(format!("Bad input: ERROR in config file: {uri} - {k} does not exist: {}", p.display())));
                }
                if !p.is_file() {
                    return Err(user(format!("Bad input: ERROR in config file: {uri} -  {k} is not a regular file: {}", p.display())));
                }
                Ok(())
            };
            let int_ok = |k: &str| -> FRes<()> { need(k)?.parse::<i32>().map(|_| ()).map_err(|_| user(format!("Bad input: ERROR in config file: {uri} - Invalid value in \"{k}\" field: {}", props.get(k).unwrap_or("")))) };
            match kind.as_str() {
                "gencode" => {
                    path_ok("gencode_fasta_path")?;
                    need("ncbi_build_version")?;
                    path_ok("src_file")?;
                    has_gencode = true;
                }
                "simplexsv" => {
                    need("xsv_delimiter")?;
                    int_ok("xsv_key_column")?;
                    need("xsv_key")?;
                    let b = need("xsv_permissive_cols")?.trim().to_lowercase();
                    if b != "true" && b != "false" {
                        return Err(user(format!("Bad input: ERROR in config file: {uri} - Invalid value in \"xsv_permissive_cols\" field: {}", props.get("xsv_permissive_cols").unwrap_or(""))));
                    }
                    path_ok("src_file")?;
                }
                "locatablexsv" => {
                    need("xsv_delimiter")?;
                    for k in ["contig_column", "start_column", "end_column"] {
                        int_ok(k)?;
                    }
                    path_ok("src_file")?;
                }
                "vcf" => path_ok("src_file")?,
                "cosmic" => path_ok("src_file")?,
                other => return Err(user(format!("Bad input: ERROR in config file: {uri} - Invalid value in \"type\" field: {other}"))),
            }
            let name = need("name")?.to_string();
            if names.contains(&name) {
                return Err(user(format!("Bad input: ERROR: contains more than one dataset of name: {name} - one is: {uri}")));
            }
            names.push(name);
            configs.push((config, props));
        }
    }
    if configs.is_empty() {
        return Err(user(format!("ERROR: Could not find any data sources for given reference: {ref_version}")));
    }
    if !has_gencode {
        return Err(user("ERROR: a Gencode datasource is required!".to_string()));
    }
    let mut factories = Vec::new();
    for (config, props) in &configs {
        let get = |k: &str| props.get(k).unwrap_or("");
        let is_b37 = props.get("isB37DataSource").is_some_and(|v| v.replace(' ', "").eq_ignore_ascii_case("true"));
        let src = resolve(get("src_file"), config);
        let mut f = match get("type").to_lowercase().as_str() {
            "gencode" => {
                let mut g = GencodeFactory::new(&src, &resolve(get("gencode_fasta_path"), config), get("version"), get("name"), props.get("ncbi_build_version").map(|s| s.to_string()), a.mode, a.user_transcripts.clone(), is_b37)?;
                g.five_prime_flank = a.five_prime_flank;
                g.three_prime_flank = a.three_prime_flank;
                g.splice_site_window = a.splice_site_window;
                g.prefer_mane = a.prefer_mane;
                for (vc, sev) in &a.severities {
                    g.severity.insert(*vc, *sev);
                }
                Factory::Gencode(Box::new(g))
            }
            "vcf" => Factory::Vcf(VcfFactory::new(get("name"), get("version"), &src, is_b37)?),
            "simplexsv" => {
                let key = match get("xsv_key") {
                    "GENE_NAME" => KeyType::GeneName,
                    "TRANSCRIPT_ID" => KeyType::TranscriptId,
                    o => return Err(FErr::Fatal(format!("java.lang.IllegalArgumentException: No enum constant SimpleKeyXsvFuncotationFactory.XsvDataKeyType.{o}"))),
                };
                let col: usize = get("xsv_key_column").parse().map_err(|_| FErr::Fatal(format!("java.lang.NumberFormatException: {}", get("xsv_key_column"))))?;
                Factory::Simple(SimpleXsv::new(get("name"), &src, get("version"), get("xsv_delimiter"), col, key, get("xsv_permissive_cols").eq_ignore_ascii_case("true"))?)
            }
            "locatablexsv" => Factory::Locatable(LocatableXsv::new(props, &src, get("version"), is_b37)?),
            "cosmic" => Factory::Cosmic(Box::new(crate::cosmic::CosmicFactory::new(&src, get("version"))?)),
            other => return Err(FErr::Fatal(format!("org.broadinstitute.hellbender.exceptions.GATKException: Unknown type of DataSourceFuncotationFactory encountered: {other}"))),
        };
        f.set_overrides(&a.overrides);
        factories.push(f);
    }
    factories.sort_by(|x, y| y.is_gencode().cmp(&x.is_gencode()).then_with(|| m2_tools::vcfrt::java_cmp(&x.info_string(), &y.info_string())));
    Ok(factories)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The outcomes of GATK 4.6.1.0 for these manifests.
    #[test]
    fn manifest_versions() {
        let d = std::env::temp_dir().join(format!("m2-funco-manifest-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let check = |version: &str| {
            std::fs::write(d.join("MANIFEST.txt"), format!("Version: garbage\n{version}\nSource: ftp://x\n")).unwrap();
            manifest_version_check(&d)
        };
        for ok in ["Version: 1.7.hg38.20230908s", "Version: 1.4.20180615", "Version:1.5.hg19.20200101", "Version: 1.7.hg2020.00120505"] {
            assert!(check(ok).is_ok(), "{ok}");
        }
        for bad in ["Version: 2.7.hg19.20200101", "Version:  1.5.hg19.20200101 x"] {
            assert!(check(bad).is_err(), "{bad}");
        }
        match check("Version: 1.9.hg19.20240101s") {
            Err(FErr::Fatal(m)) => assert!(m.contains("Yours:                       1.9.192024101\n"), "{m}"),
            _ => panic!("a version 1.9 must be refused"),
        }
        let _ = std::fs::remove_dir_all(&d);
    }
}

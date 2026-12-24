//! Picard `LiftoverVcf` (3.3.0, as bundled with GATK 4.6.1.0): the records of a VCF moved to the coordinates of
//! another reference through a UCSC chain file (`htsjdk.samtools.liftover.LiftOver`), sorted by the target
//! dictionary; what cannot be lifted goes to the REJECT file with the reason as its filter.

use crate::merge_vcfs::{absolute, contig_lines_of, read_dict_file, VcfStream};
use crate::select_variants::variant_type;
use crate::vcfrt::{header_line_id, java_cmp, sorted_sample_order, Genos, Site};
use crate::Res;
use m2_filter::vcf::{is_symbolic, merged_sorted_header, open_text, Record, VcfHeader};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, Write};
use std::path::{Path, PathBuf};

pub const FILTER_CANNOT_LIFTOVER_REV_COMP: &str = "CannotLiftOver";
pub const FILTER_NO_TARGET: &str = "NoTarget";
pub const FILTER_MISMATCHING_REF_ALLELE: &str = "MismatchedRefAllele";
pub const FILTER_INDEL_STRADDLES_TWO_INTERVALS: &str = "IndelStraddlesMultipleIntervals";

const REJECT_FILTER_LINES: [&str; 4] = [
    "##FILTER=<ID=CannotLiftOver,Description=\"Liftover of a variant that needed reverse-complementing failed for unknown reasons.\">",
    "##FILTER=<ID=NoTarget,Description=\"Variant could not be lifted between genome builds.\">",
    "##FILTER=<ID=MismatchedRefAllele,Description=\"Reference allele does not match reference genome sequence after liftover.\">",
    "##FILTER=<ID=IndelStraddlesMultipleIntervals,Description=\"Reference allele in Indel is straddling multiple intervals in the chain, and so the results are not well defined.\">",
];
const REJECT_INFO_LINES: [&str; 2] = [
    "##INFO=<ID=AttemptedLocus,Number=1,Type=String,Description=\"The locus of the variant in the TARGET prior to failing due to reference allele mismatching to the target reference.\">",
    "##INFO=<ID=AttemptedAlleles,Number=1,Type=String,Description=\"The alleles of the variant in the TARGET prior to failing due to reference allele mismatching to the target reference.\">",
];
const ORIGINAL_POSITION_LINES: [&str; 3] = [
    "##INFO=<ID=OriginalContig,Number=1,Type=String,Description=\"The name of the source contig/chromosome prior to liftover.\">",
    "##INFO=<ID=OriginalStart,Number=1,Type=String,Description=\"The position of the variant on the source contig prior to liftover.\">",
    "##INFO=<ID=OriginalAlleles,Number=R,Type=String,Description=\"A list of the original alleles (including REF) of the variant prior to liftover.  If the alleles were not changed during liftover, this attribute will be omitted.\">",
];
const SWAPPED_LINE: &str = "##INFO=<ID=SwappedAlleles,Number=0,Type=Flag,Description=\"The REF and the ALT alleles have been swapped in liftover due to changes in the reference. It is possible that not all INFO annotations reflect this swap, and in the genotypes, only the GT, PL, and AD fields have been modified. You should check the TAGS_TO_REVERSE parameter that was used during the LiftOver to be sure.\">";
const REV_COMPED_LINE: &str = "##INFO=<ID=ReverseComplementedAlleles,Number=0,Type=Flag,Description=\"The REF and the ALT alleles have been reverse complemented in liftover since the mapping from the previous reference to the current one was on the negative strand.\">";

#[derive(Clone, Debug)]
pub struct LiftArgs {
    pub input: String,
    pub output: PathBuf,
    pub chain: PathBuf,
    pub reject: PathBuf,
    /// FASTA of the target build; its `.dict` gives the contigs of the output
    pub reference: PathBuf,
    pub warn_on_missing_contig: bool,
    pub write_original_position: bool,
    pub write_original_alleles: bool,
    pub min_match: f64,
    pub allow_missing_fields_in_header: bool,
    pub recover_swapped_ref_alt: bool,
    pub tags_to_reverse: Vec<String>,
    pub tags_to_drop: Vec<String>,
    pub disable_sort: bool,
}

impl Default for LiftArgs {
    fn default() -> Self {
        LiftArgs {
            input: String::new(),
            output: PathBuf::new(),
            chain: PathBuf::new(),
            reject: PathBuf::new(),
            reference: PathBuf::new(),
            warn_on_missing_contig: false,
            write_original_position: false,
            write_original_alleles: false,
            min_match: 1.0,
            allow_missing_fields_in_header: false,
            recover_swapped_ref_alt: false,
            tags_to_reverse: vec!["AF".to_string()],
            tags_to_drop: vec!["MAX_AF".to_string()],
            disable_sort: false,
        }
    }
}

// ------------------------------------------------------------------------------------------------------------
// chains
// ------------------------------------------------------------------------------------------------------------

/// `htsjdk.samtools.liftover.Chain`: an alignment of a stretch of the source ("from") to the target ("to") as
/// gap-free blocks; coordinates 0-based, half open.
#[derive(Clone, Debug, PartialEq)]
pub struct Chain {
    pub from_name: String,
    pub from_start: i64,
    pub from_end: i64,
    pub to_name: String,
    pub to_size: i64,
    pub to_opposite_strand: bool,
    pub id: i64,
    /// (from start, to start, length)
    pub blocks: Vec<(i64, i64, i64)>,
}

/// An interval of the target: 1-based, closed.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Target {
    pub contig: String,
    pub start: i64,
    pub end: i64,
    pub negative_strand: bool,
}

/// Java `Pattern.compile("\\s").split(line)`: fields between single whitespace characters, trailing empty ones
/// dropped.
fn split_ws(line: &str) -> Vec<&str> {
    let mut f: Vec<&str> = line.split(|c: char| matches!(c, ' ' | '\t' | '\n' | '\x0B' | '\x0C' | '\r')).collect();
    while f.len() > 1 && f.last() == Some(&"") {
        f.pop();
    }
    f
}

/// `Chain.loadChains`
pub fn load_chains(path: &Path) -> Res<Vec<Chain>> {
    let reader = open_text(path).map_err(|e| format!("Cannot read non-existent file: {} ({e})", absolute(path).display()))?;
    let lines: Vec<String> = reader.lines().collect::<Result<_, _>>()?;
    let fail = |what: &str, line_no: usize| -> Box<dyn std::error::Error + Send + Sync> { format!("htsjdk.samtools.SAMException: {what} in chain file {} at line {line_no}", path.display()).into() };
    let mut chains = Vec::new();
    let mut i = 0usize;
    loop {
        while i < lines.len() && lines[i].starts_with('#') {
            i += 1;
        }
        if i >= lines.len() {
            break;
        }
        let f = split_ws(&lines[i]);
        i += 1;
        if f.len() != 13 {
            return Err(fail("chain line has wrong number of fields", i));
        }
        if f[0] != "chain" {
            return Err(fail("chain line does not start with 'chain'", i));
        }
        let int = |s: &str| s.parse::<i64>().map_err(|_| fail("Invalid field", i));
        f[1].parse::<f64>().map_err(|_| fail("Invalid field", i))?;
        let mut chain = Chain {
            from_name: f[2].to_string(),
            from_start: int(f[5])?,
            from_end: int(f[6])?,
            to_name: f[7].to_string(),
            to_size: int(f[8])?,
            to_opposite_strand: f[9] == "-",
            id: int(f[12])?,
            blocks: Vec::new(),
        };
        int(f[3])?;
        let to_chain_start = int(f[10])?;
        int(f[11])?;
        let (mut from_block, mut to_block) = (chain.from_start, to_chain_start);
        let mut saw_last = false;
        loop {
            if i >= lines.len() || lines[i].is_empty() {
                i += 1;
                if !saw_last {
                    return Err(fail("Reached end of chain without seeing terminal block", i.min(lines.len())));
                }
                break;
            }
            if saw_last {
                return Err(fail("Terminal block seen before end of chain", i + 1));
            }
            let b = split_ws(&lines[i]);
            i += 1;
            if b.len() == 1 {
                saw_last = true;
            } else if b.len() != 3 {
                return Err(fail("Block line has unexpected number of fields", i));
            }
            let size = b[0].parse::<i64>().map_err(|_| format!("java.lang.NumberFormatException: For input string: \"{}\"", b[0]))?;
            chain.blocks.push((from_block, to_block, size));
            if !saw_last {
                from_block += b[1].parse::<i64>().map_err(|_| format!("java.lang.NumberFormatException: For input string: \"{}\"", b[1]))? + size;
                to_block += b[2].parse::<i64>().map_err(|_| format!("java.lang.NumberFormatException: For input string: \"{}\"", b[2]))? + size;
            }
        }
        chains.push(chain);
    }
    Ok(chains)
}

/// `LiftOver.liftOver(interval, liftOverMinMatch)` for the 1-based closed interval `start..=end` of `contig`: the
/// target, when exactly one chain covers at least `min_match` of the interval.
pub fn lift_over(chains: &[Chain], contig: &str, start: i64, end: i64, min_match: f64) -> Option<Target> {
    let length = end - start + 1;
    let min_match_size = min_match * length as f64;
    let mut hit: Option<Target> = None;
    for chain in chains.iter().filter(|c| c.from_name == contig && c.from_start < end && c.from_end >= start) {
        // targetIntersection
        let (s, e) = (start - 1, end);
        let mut intersection = 0i64;
        let mut first: Option<usize> = None;
        let (mut last, mut start_offset, mut offset_from_end) = (0usize, 0i64, 0i64);
        for (i, &(from, _, len)) in chain.blocks.iter().enumerate() {
            let from_end = from + len;
            if from >= e {
                break;
            } else if from_end <= s {
                continue;
            }
            if first.is_none() {
                first = Some(i);
                start_offset = (s - from).max(0);
            }
            last = i;
            offset_from_end = (from_end - e).max(0);
            intersection += e.min(from_end) - s.max(from);
        }
        let Some(first) = first else { continue };
        if intersection == 0 || (intersection as f64) < min_match_size {
            continue;
        }
        if hit.is_some() {
            return None;
        }
        // createToInterval
        let mut to_start = chain.blocks[first].1 + start_offset;
        let mut to_end = chain.blocks[last].1 + chain.blocks[last].2 - offset_from_end;
        if to_end <= to_start || to_start < 0 {
            // htsjdk throws "Something strange lifting over interval"
            return None;
        }
        if chain.to_opposite_strand {
            let (ns, ne) = (chain.to_size - to_end, chain.to_size - to_start);
            to_start = ns;
            to_end = ne;
        }
        hit = Some(Target { contig: chain.to_name.clone(), start: to_start + 1, end: to_end, negative_strand: chain.to_opposite_strand });
    }
    hit
}

// ------------------------------------------------------------------------------------------------------------
// the reference as htsjdk reads it for Picard: the bytes of the file, case kept
// ------------------------------------------------------------------------------------------------------------

fn load_fasta_raw(path: &Path) -> Res<HashMap<String, Vec<u8>>> {
    let reader = open_text(path).map_err(|e| format!("Cannot read non-existent file: {} ({e})", absolute(path).display()))?;
    let mut out: HashMap<String, Vec<u8>> = HashMap::new();
    let mut current: Option<String> = None;
    for line in reader.lines() {
        let line = line?;
        if let Some(name) = line.strip_prefix('>') {
            let name = name.split_whitespace().next().unwrap_or("").to_string();
            out.insert(name.clone(), Vec::new());
            current = Some(name);
        } else if let Some(c) = &current {
            out.get_mut(c).unwrap().extend(line.bytes().filter(|b| !b.is_ascii_whitespace()));
        }
    }
    Ok(out)
}

fn reverse_complement(s: &str) -> String {
    s.bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            b'T' => 'A',
            b'a' => 't',
            b'c' => 'g',
            b'g' => 'c',
            b't' => 'a',
            o => o as char,
        })
        .collect()
}

fn is_plain(a: &str) -> bool {
    !is_symbolic(a) && a != "*"
}

/// `LiftoverUtils.leftAlignVariant`: the new (start, end, alleles); the symbolic and `*` alleles stay.
fn left_align(start: i64, end: i64, alleles: &[String], reference: &[u8]) -> Res<(i64, i64, Vec<String>)> {
    let mut bases: Vec<Option<Vec<u8>>> = alleles.iter().map(|a| is_plain(a).then(|| a.as_bytes().to_vec())).collect();
    let (mut the_start, mut the_end) = (start, end);
    let one_group = |bases: &[Option<Vec<u8>>], at_end: bool| -> bool {
        let set: HashSet<u8> = bases.iter().flatten().map(|a| if at_end { a[a.len() - 1] } else { a[0] }).collect();
        set.len() == 1
    };
    loop {
        let (old_start, old_end) = (the_start, the_end);
        if one_group(&bases, true) && the_end > 1 {
            for a in bases.iter_mut().flatten() {
                a.pop();
            }
            the_end -= 1;
        }
        if bases.iter().flatten().any(|a| a.is_empty()) {
            if the_start > 1 {
                let extra = *reference.get(the_start as usize - 2).ok_or("java.lang.ArrayIndexOutOfBoundsException in LiftoverUtils.leftAlignVariant")?;
                for a in bases.iter_mut().flatten() {
                    a.insert(0, extra);
                }
                the_start -= 1;
            } else {
                let extra = *reference.get(the_end as usize).ok_or("java.lang.ArrayIndexOutOfBoundsException in LiftoverUtils.leftAlignVariant")?;
                for a in bases.iter_mut().flatten() {
                    a.push(extra);
                }
                the_end += 1;
            }
        }
        if the_start == old_start && the_end == old_end {
            break;
        }
    }
    while bases.iter().flatten().all(|a| a.len() >= 2) && one_group(&bases, false) {
        for a in bases.iter_mut().flatten() {
            a.remove(0);
        }
        the_start += 1;
    }
    let mut out = Vec::with_capacity(alleles.len());
    for (a, b) in alleles.iter().zip(bases) {
        match b {
            None => out.push(a.clone()),
            Some(b) => {
                let s = String::from_utf8_lossy(&b).to_ascii_uppercase();
                if !s.bytes().all(|c| matches!(c, b'A' | b'C' | b'G' | b'T' | b'N')) {
                    return Err(format!("java.lang.IllegalArgumentException: Unexpected base in allele bases '{s}'").into());
                }
                out.push(s);
            }
        }
    }
    Ok((the_start, the_end, out))
}

/// `source.getEnd()` as the VCF codec sets it: the END attribute when it is an integer.
fn source_end(r: &Record) -> i64 {
    r.info.iter().find(|(k, _)| k == "END").and_then(|(_, v)| v.as_deref()).and_then(|v| v.parse::<i64>().ok()).unwrap_or(r.pos + r.alleles[0].len() as i64 - 1)
}

/// `Allele.toString()`
fn allele_string(a: &str, reference: bool) -> String {
    if reference {
        format!("{a}*")
    } else {
        a.to_string()
    }
}

/// `LiftoverUtils.swapRefAlt` of a biallelic SNP.
fn swap_ref_alt(site: &mut Site, n_samples: usize, to_reverse: &[String], to_drop: &[String]) -> Res<()> {
    let at = format!("{}:{}", site.contig, site.pos);
    site.alleles.swap(0, 1);
    if !matches!(site.genotypes, Genos::None) {
        for g in site.decode_genotypes(n_samples)?.iter_mut() {
            for a in g.alleles.iter_mut().flatten() {
                *a = 1 - *a;
            }
            match &mut g.ad {
                Some(ad) if ad.len() == 2 => ad.reverse(),
                ad => *ad = None,
            }
            match &mut g.pl {
                Some(pl) if pl.len() == 3 => pl.reverse(),
                pl => *pl = None,
            }
        }
    }
    let keys: Vec<String> = site.info.iter().map(|(k, _)| k.clone()).collect();
    for key in keys {
        if to_drop.contains(&key) {
            site.remove_attr(&key);
        } else if to_reverse.contains(&key) {
            let value = site.info.iter().find(|(k, _)| *k == key).and_then(|(_, v)| v.clone());
            match value.as_deref() {
                Some(".") => {}
                Some(v) if !v.contains(',') => {
                    let x: f64 = m2_filter::vcf::parse_java_double(v).ok_or_else(|| format!("java.lang.NumberFormatException: For input string: \"{v}\" ({key} at {at})"))?;
                    site.set_attr(&key, m2_genotype::javafmt::format_vcf_double(1.0 - x));
                }
                _ => return Err(format!("java.lang.ClassCastException: the {key} attribute at {at} is not a single number").into()),
            }
        }
    }
    site.info.retain(|(k, _)| k != "SwappedAlleles");
    site.info.push(("SwappedAlleles".to_string(), None));
    Ok(())
}

/// What `VCFEncoder` requires of a record unless missing header fields are allowed.
struct HeaderKeys {
    info: HashSet<String>,
    filter: HashSet<String>,
    format: HashSet<String>,
    allow_missing: bool,
}

impl HeaderKeys {
    fn new(lines: &[String], allow_missing: bool) -> HeaderKeys {
        let ids = |kind: &str| lines.iter().filter(|l| l.starts_with(kind)).filter_map(|l| header_line_id(l)).map(str::to_string).collect::<HashSet<_>>();
        HeaderKeys { info: ids("##INFO=<"), filter: ids("##FILTER=<"), format: ids("##FORMAT=<"), allow_missing }
    }

    fn check(&self, site: &Site) -> Res<()> {
        if self.allow_missing {
            return Ok(());
        }
        let missing = |id: &str, field: &str| -> Box<dyn std::error::Error + Send + Sync> {
            format!("java.lang.IllegalStateException: Key {id} found in VariantContext field {field} at {}:{} but this key isn't defined in the VCFHeader.  We require all VCFs to have complete VCF headers by default.", site.contig, site.pos).into()
        };
        if let Some(f) = &site.filters {
            if let Some(name) = f.iter().find(|n| !self.filter.contains(*n)) {
                return Err(missing(name, "FILTER"));
            }
        }
        if let Some((k, _)) = site.info.iter().find(|(k, _)| !self.info.contains(k)) {
            return Err(missing(k, "INFO"));
        }
        if let Genos::Decoded(g) = &site.genotypes {
            if let Some(enc) = crate::vcfrt::encode_genotypes(g)? {
                let keys = enc.split('\t').next().unwrap_or("");
                if let Some(k) = keys.split(':').find(|k| !k.is_empty() && !self.format.contains(*k)) {
                    return Err(missing(k, "FORMAT"));
                }
            }
        }
        Ok(())
    }
}

#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct LiftSummary {
    pub total: usize,
    pub failed_liftover: usize,
    pub failed_allele_check: usize,
    pub swapped_ref_alt: usize,
    pub lifted_by_source: BTreeMap<String, usize>,
    pub rejects_by_source: BTreeMap<String, usize>,
    pub lifted_by_target: BTreeMap<String, usize>,
}

impl LiftSummary {
    pub fn lifted(&self) -> usize {
        self.lifted_by_target.values().sum()
    }
}

fn write_header(w: &mut dyn Write, lines: &[String], samples: &[String]) -> Res<()> {
    for l in lines {
        writeln!(w, "{l}")?;
    }
    let mut chrom = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO".to_string();
    if !samples.is_empty() {
        chrom.push_str("\tFORMAT\t");
        chrom.push_str(&samples.join("\t"));
    }
    writeln!(w, "{chrom}")?;
    Ok(())
}

/// Runs the tool.
pub fn run_liftover_vcf(a: &LiftArgs) -> Res<LiftSummary> {
    for (p, what) in [(Path::new(&a.input), "INPUT"), (a.reference.as_path(), "REFERENCE_SEQUENCE"), (a.chain.as_path(), "CHAIN")] {
        if !p.is_file() {
            return Err(format!("Cannot read non-existent file: {} ({what})", absolute(p).display()).into());
        }
    }
    let chains = load_chains(&a.chain)?;
    let dict_path = crate::calibrate_dragstr::dictionary_path_of(&a.reference).ok_or_else(|| format!("Reference {} must have an associated Dictionary .dict file in the same directory.", absolute(&a.reference).display()))?;
    let dict = read_dict_file(&dict_path)?;
    let contig_index: HashMap<&str, usize> = dict.iter().enumerate().map(|(i, (n, _, _))| (n.as_str(), i)).collect();
    let fasta = load_fasta_raw(&a.reference)?;
    for (n, len, _) in &dict {
        match fasta.get(n) {
            Some(b) if b.len() as i64 == *len => {}
            _ => return Err(format!("the sequence dictionary {} does not describe {} (contig {n})", dict_path.display(), a.reference.display()).into()),
        }
    }

    let mut input = VcfStream::open(&a.input)?;
    let in_samples = input.header.samples.clone();
    let sorted_order = sorted_sample_order(&in_samples);
    let out_samples: Vec<String> = sorted_order.iter().map(|&i| in_samples[i].clone()).collect();

    // the output header: the input lines without ##reference, the contigs of the target dictionary
    let kept: Vec<String> = input.header.meta_lines.iter().filter(|l| !l.starts_with("##reference=") && !l.starts_with("##contig=")).cloned().collect();
    let mut add: Vec<String> = contig_lines_of(&dict);
    if a.write_original_position {
        add.extend(ORIGINAL_POSITION_LINES.iter().map(|s| s.to_string()));
    }
    add.push(SWAPPED_LINE.to_string());
    add.push(REV_COMPED_LINE.to_string());
    add.push(format!("##reference=file:{}", absolute(&a.reference).display()));
    let out_lines = merged_sorted_header(&kept, &[], &add);
    let mut out_header = VcfHeader { meta_lines: out_lines.clone(), samples: out_samples.clone(), ..Default::default() };
    for l in &out_lines {
        out_header.parse_info_line(l);
    }
    let out_keys = HeaderKeys::new(&out_lines, a.allow_missing_fields_in_header);

    let reject_add: Vec<String> = REJECT_FILTER_LINES.iter().chain(REJECT_INFO_LINES.iter()).map(|s| s.to_string()).collect();
    let reject_lines = merged_sorted_header(&input.header.meta_lines, &[], &reject_add);
    let mut reject_header = VcfHeader { meta_lines: reject_lines.clone(), samples: in_samples.clone(), ..Default::default() };
    for l in &reject_lines {
        reject_header.parse_info_line(l);
    }
    let reject_keys = HeaderKeys::new(&reject_lines, a.allow_missing_fields_in_header);

    let mut out = crate::vcf_index::create_vcf(&a.output, false).map_err(|e| format!("{}: {e}", a.output.display()))?;
    write_header(&mut out, &out_lines, &out_samples)?;
    let mut rejects = crate::vcf_index::create_vcf(&a.reject, false).map_err(|e| format!("{}: {e}", a.reject.display()))?;
    write_header(&mut rejects, &reject_lines, &in_samples)?;

    let mut summary = LiftSummary::default();
    let mut lifted: Vec<(usize, i64, Site)> = Vec::new();
    fn bump(m: &mut BTreeMap<String, usize>, k: &str) {
        *m.entry(k.to_string()).or_insert(0) += 1;
    }
    while let Some(r) = input.next_record()? {
        summary.total += 1;
        let source = Site::from_record(&r, &in_samples)?;
        let mut reject = |filter: &str, extra: &[(&str, String)], summary: &mut LiftSummary, allele_check: bool| -> Res<()> {
            let mut s = source.clone();
            // VariantContextBuilder.filter(String) adds to the filters of the record
            let f = s.filters.get_or_insert_with(Vec::new);
            if !f.iter().any(|x| x == filter) {
                f.push(filter.to_string());
            }
            for (k, v) in extra {
                s.set_attr(k, v.clone());
            }
            reject_keys.check(&s)?;
            writeln!(rejects, "{}", s.to_line(&reject_header.info)?)?;
            if allele_check {
                summary.failed_allele_check += 1;
            } else {
                summary.failed_liftover += 1;
            }
            bump(&mut summary.rejects_by_source, &source.contig);
            Ok(())
        };
        let Some(target) = lift_over(&chains, &r.contig, r.pos, source_end(&r), a.min_match) else {
            reject(FILTER_NO_TARGET, &[], &mut summary, false)?;
            continue;
        };
        if r.alleles[0].len() as i64 != target.end - target.start + 1 {
            reject(FILTER_INDEL_STRADDLES_TWO_INTERVALS, &[], &mut summary, false)?;
            continue;
        }
        let Some(reference) = fasta.get(&target.contig).filter(|_| contig_index.contains_key(target.contig.as_str())) else {
            reject(FILTER_NO_TARGET, &[], &mut summary, false)?;
            let message = format!("Encountered a contig, {} that is not part of the target reference.", target.contig);
            if a.warn_on_missing_contig {
                eprintln!("WARNING\tLiftoverVcf\t{message}");
                continue;
            }
            return Err(message.into());
        };

        // LiftoverUtils.liftVariant
        let mut site = source.clone();
        site.contig = target.contig.clone();
        site.pos = target.start;
        let mut stop = target.end;
        if target.negative_strand {
            site.alleles = source.alleles.iter().map(|x| if is_plain(x) { reverse_complement(x) } else { x.clone() }).collect();
            let plain_other = |x: &&String| is_plain(x);
            let indel = if source.alleles[0].len() != 1 { source.alleles[1..].iter().any(|x| is_plain(x)) } else { source.alleles.iter().filter(plain_other).any(|x| x.len() != 1) };
            if indel {
                let on_reference = reference.get(target.start as usize - 1..target.end as usize).map(|b| b.eq_ignore_ascii_case(site.alleles[0].as_bytes())).unwrap_or(false);
                if !on_reference {
                    reject(FILTER_CANNOT_LIFTOVER_REV_COMP, &[], &mut summary, false)?;
                    continue;
                }
                let (s, e, alleles) = left_align(target.start, target.end, &site.alleles, reference)?;
                site.pos = s;
                stop = e;
                site.alleles = alleles;
            }
            // fixGenotypes: new Genotype objects (written re-encoded) unless no allele changed
            if site.alleles != source.alleles && !matches!(site.genotypes, Genos::None) {
                site.decode_genotypes(in_samples.len())?;
            }
        }
        if source.has_attr("END") && !site.alleles.iter().any(|x| is_symbolic(x)) {
            site.set_attr("END", stop.to_string());
        } else {
            site.remove_attr("END");
        }
        // builder.filters(source.getFilters()): the empty set of an unfiltered record is written as PASS
        site.filters.get_or_insert_with(Vec::new);
        site.remove_attr("SwappedAlleles");
        site.remove_attr("ReverseComplementedAlleles");
        if target.negative_strand {
            site.info.push(("ReverseComplementedAlleles".to_string(), None));
        }
        if a.write_original_position {
            site.set_attr("OriginalContig", source.contig.clone());
            site.set_attr("OriginalStart", source.pos.to_string());
        }
        if a.write_original_alleles && source.alleles != site.alleles {
            site.set_attr("OriginalAlleles", source.alleles.join(","));
        }

        // tryToAddVariant
        let end = if site.alleles.iter().any(|x| is_symbolic(x)) { stop } else { site.pos + site.alleles[0].len() as i64 - 1 };
        let ref_bases = reference.get(site.pos as usize - 1..end as usize).ok_or_else(|| format!("java.lang.StringIndexOutOfBoundsException: {}:{}-{} is beyond the end of the target contig", site.contig, site.pos, end))?;
        if !ref_bases.eq_ignore_ascii_case(site.alleles[0].as_bytes()) {
            let swappable = site.alleles.len() == 2 && variant_type(&site.alleles, false) == "SNP" && ref_bases.eq_ignore_ascii_case(site.alleles[1].as_bytes());
            if swappable {
                summary.swapped_ref_alt += 1;
            }
            if swappable && a.recover_swapped_ref_alt {
                swap_ref_alt(&mut site, in_samples.len(), &a.tags_to_reverse, &a.tags_to_drop)?;
            } else {
                let locus = format!("{}:{}-{}", site.contig, site.pos, end);
                let alleles = format!("{}->{}", allele_string(&site.alleles[0], true), site.alleles[1..].join(","));
                reject(FILTER_MISMATCHING_REF_ALLELE, &[("AttemptedLocus", locus), ("AttemptedAlleles", alleles)], &mut summary, true)?;
                continue;
            }
        }
        bump(&mut summary.lifted_by_source, &source.contig);
        bump(&mut summary.lifted_by_target, &site.contig);
        site.reorder_samples(&sorted_order);
        if a.disable_sort {
            out_keys.check(&site)?;
            writeln!(out, "{}", site.to_line(&out_header.info)?)?;
        } else {
            lifted.push((contig_index[site.contig.as_str()], site.pos, site));
        }
    }
    rejects.flush()?;
    drop(rejects);
    // SortingCollection with the comparator of the output header: contig, start; a stable sort
    lifted.sort_by(|x, y| (x.0, x.1).cmp(&(y.0, y.1)));
    for (_, _, site) in &lifted {
        out_keys.check(site)?;
        writeln!(out, "{}", site.to_line(&out_header.info)?)?;
    }
    out.flush()?;
    drop(out);
    if !a.disable_sort {
        let index_dict: Vec<(String, i64)> = dict.iter().map(|(n, l, _)| (n.clone(), *l)).collect();
        crate::vcf_index::finish_vcf_output_with_dict(&a.output, true, false, Some(&index_dict), None)?;
    }
    let _ = java_cmp;
    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn chains() -> Vec<Chain> {
        vec![
            Chain { from_name: "chrM".into(), from_start: 0, from_end: 8569, to_name: "chrM".into(), to_size: 16569, to_opposite_strand: false, id: 1, blocks: vec![(0, 8000, 8569)] },
            Chain { from_name: "chrM".into(), from_start: 8569, from_end: 16569, to_name: "chrM".into(), to_size: 16569, to_opposite_strand: false, id: 2, blocks: vec![(8569, 0, 8000)] },
        ]
    }

    #[test]
    fn shift_back() {
        let c = chains();
        let t = |s, e| lift_over(&c, "chrM", s, e, 1.0).map(|t| (t.start, t.end));
        assert_eq!(t(1, 1), Some((8001, 8001)));
        assert_eq!(t(8569, 8569), Some((16569, 16569)));
        assert_eq!(t(8570, 8570), Some((1, 1)));
        assert_eq!(t(16569, 16569), Some((8000, 8000)));
        // across the junction of the two chains: no chain holds all of it
        assert_eq!(t(8569, 8570), None);
        assert_eq!(lift_over(&c, "chr1", 5, 5, 1.0), None);
    }

    #[test]
    fn negative_strand_and_gaps() {
        // 100 bases of "a" onto the reverse strand of a 100 base "b", in blocks 0-40 and 50-100 (b: 0-40, 40-90)
        let c = vec![Chain { from_name: "a".into(), from_start: 0, from_end: 100, to_name: "b".into(), to_size: 100, to_opposite_strand: true, id: 1, blocks: vec![(0, 0, 40), (50, 40, 50)] }];
        let t = lift_over(&c, "a", 1, 1, 1.0).unwrap();
        assert_eq!((t.start, t.end, t.negative_strand), (100, 100, true));
        let t = lift_over(&c, "a", 51, 52, 1.0).unwrap();
        assert_eq!((t.start, t.end), (59, 60));
        // in the gap
        assert_eq!(lift_over(&c, "a", 45, 45, 1.0), None);
        // half in the gap: below the minimum match of 1.0, enough for 0.5
        assert_eq!(lift_over(&c, "a", 40, 41, 1.0), None);
        assert!(lift_over(&c, "a", 40, 41, 0.5).is_some());
    }

    #[test]
    fn left_align_after_reverse_complement() {
        //            1234567890
        let reference = b"GGACACACTT";
        // a deletion of one CA written at its right end: ACA -> A at 5..7
        let (s, e, alleles) = left_align(5, 7, &["ACA".to_string(), "A".to_string()], reference).unwrap();
        assert_eq!((s, e, alleles), (2, 4, vec!["GAC".to_string(), "G".to_string()]));
    }
}

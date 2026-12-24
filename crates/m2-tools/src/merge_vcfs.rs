//! Picard `MergeVcfs` (3.3.0, as bundled with GATK 4.6.1.0): merges sorted VCFs with the same samples by contig
//! and position, with the merged header of `VCFUtils.smartMergeHeaders`.

use crate::vcfrt::{header_line_id, header_line_key, java_cmp};
use crate::Res;
use m2_filter::vcf::{merged_sorted_header, open_text, Record, VcfHeader};
use std::collections::HashMap;
use std::io::{BufRead, Write};
use std::path::{Path, PathBuf};

#[derive(Clone, Debug, Default)]
pub struct MergeArgs {
    pub inputs: Vec<String>,
    pub output: PathBuf,
    pub sequence_dictionary: Option<PathBuf>,
    pub comments: Vec<String>,
    pub create_index: bool,
    pub create_md5: bool,
}

/// `IOUtil.unrollPaths`: a `.list` file stands for the paths in it, one per line.
pub fn unroll_paths(inputs: &[String]) -> Res<Vec<String>> {
    let mut out = Vec::new();
    for i in inputs {
        if i.ends_with(".list") {
            let text = std::fs::read_to_string(i).map_err(|e| format!("{i}: {e}"))?;
            let inner: Vec<String> = text.lines().map(str::trim).filter(|l| !l.is_empty()).map(str::to_string).collect();
            out.extend(unroll_paths(&inner)?);
        } else {
            out.push(i.clone());
        }
    }
    Ok(out)
}

/// A VCF read record by record.
pub struct VcfStream {
    pub path: String,
    pub header: VcfHeader,
    reader: Box<dyn BufRead>,
    line: String,
}

impl VcfStream {
    pub fn open(path: &str) -> Res<VcfStream> {
        let p = Path::new(path);
        if !p.is_file() {
            return Err(format!("Cannot read non-existent file: {}", absolute(p).display()).into());
        }
        let mut reader = open_text(p).map_err(|e| format!("{path}: {e}"))?;
        let mut header = VcfHeader::default();
        let mut line = String::new();
        loop {
            line.clear();
            if reader.read_line(&mut line)? == 0 {
                return Err(format!("{path}: no #CHROM header line; not a VCF?").into());
            }
            let l = line.trim_end_matches(['\n', '\r']);
            if l.starts_with("##") {
                header.parse_info_line(l);
                header.meta_lines.push(l.to_string());
            } else if l.starts_with('#') {
                header.chrom_line = l.to_string();
                header.samples = l.split('\t').skip(9).map(str::to_string).collect();
                break;
            } else if !l.is_empty() {
                return Err(format!("{path}: data line before the #CHROM header line").into());
            }
        }
        Ok(VcfStream { path: path.to_string(), header, reader, line })
    }

    pub fn next_record(&mut self) -> Res<Option<Record>> {
        loop {
            self.line.clear();
            if self.reader.read_line(&mut self.line)? == 0 {
                return Ok(None);
            }
            let l = self.line.trim_end_matches(['\n', '\r']);
            if l.is_empty() {
                continue;
            }
            return Ok(Some(Record::parse(l, &self.header).map_err(|e| format!("{}: {e}", self.path))?));
        }
    }
}

pub fn absolute(p: &Path) -> PathBuf {
    if p.is_absolute() { p.to_path_buf() } else { std::env::current_dir().map(|d| d.join(p)).unwrap_or_else(|_| p.to_path_buf()) }
}

/// Fields of a structured header line (`##INFO=<ID=x,Number=1,...>`), values without their quotes.
pub fn structured_fields(line: &str) -> Vec<(String, String)> {
    let Some((_, rest)) = line.split_once("=<") else { return Vec::new() };
    let rest = rest.strip_suffix('>').unwrap_or(rest);
    let mut out = Vec::new();
    let (mut key, mut val, mut in_key, mut quoted, mut prev) = (String::new(), String::new(), true, false, '\0');
    for c in rest.chars() {
        if in_key {
            if c == '=' {
                in_key = false;
            } else if c == ',' {
                key.clear();
            } else {
                key.push(c);
            }
        } else if c == '"' && prev != '\\' {
            quoted = !quoted;
        } else if c == ',' && !quoted {
            out.push((std::mem::take(&mut key), std::mem::take(&mut val)));
            in_key = true;
        } else {
            val.push(c);
        }
        prev = c;
    }
    if !in_key {
        out.push((key, val));
    }
    out
}

fn field<'a>(fields: &'a [(String, String)], key: &str) -> Option<&'a str> {
    fields.iter().find(|(k, _)| k == key).map(|(_, v)| v.as_str())
}

/// Lines of a header in `VCFHeader.getMetaDataInSortedOrder` order (without `##fileformat`).
fn sorted_meta(lines: &[String]) -> Vec<String> {
    merged_sorted_header(lines, &[], &[]).into_iter().skip(1).collect()
}

/// `VCFUtils.smartMergeHeaders`: one line per key (and ID), the first header that has it wins; INFO / FORMAT lines
/// that differ in Number or Type are reconciled as htsjdk does. Lines without an ID in htsjdk's eyes go by their key
/// alone: of two `##source` or `##GATKCommandLine` lines only the first (in sorted order) stays. Picard keeps the
/// headers in a `HashSet`, so which header comes first is not defined there; here it is the order of the inputs.
pub fn smart_merge_headers(headers: &[Vec<String>]) -> Res<Vec<String>> {
    let mut order: Vec<String> = Vec::new();
    let mut map: HashMap<String, String> = HashMap::new();
    let mut v43 = false;
    for (n, h) in headers.iter().enumerate() {
        let is43 = h.iter().any(|l| l.starts_with("##fileformat=VCFv4.3"));
        if n > 0 && is43 != v43 {
            return Err("Attempting to merge a VCFHeader containing an incompatible version: VCFv4.3 headers can only be merged with other VCFv4.3 headers".into());
        }
        v43 = is43;
        for line in sorted_meta(h) {
            let mut key = header_line_key(&line).to_string();
            // the lines htsjdk parses as ID lines; any other line (also `##GATKCommandLine=<ID=..>`) goes by its key
            let structured = line.contains("=<") && (matches!(key.as_str(), "INFO" | "FILTER" | "FORMAT" | "contig" | "ALT" | "META" | "SAMPLE") || (key == "PEDIGREE" && is43));
            if let (true, Some(id)) = (structured, header_line_id(&line)) {
                key = format!("{key}-{id}");
            }
            let Some(other) = map.get(&key).cloned() else {
                order.push(key.clone());
                map.insert(key, line);
                continue;
            };
            if other == line {
                continue;
            }
            let kind = header_line_key(&line);
            if (kind == "INFO" || kind == "FORMAT") && structured {
                let (a, b) = (structured_fields(&line), structured_fields(&other));
                let (ta, tb) = (field(&a, "Type"), field(&b, "Type"));
                let (na, nb) = (field(&a, "Number"), field(&b, "Number"));
                if ta != tb || na != nb {
                    if ta == tb {
                        // the Number of the line kept becomes '.'
                        let fixed = match nb {
                            Some(nb) => other.replacen(&format!("Number={nb},"), "Number=.,", 1),
                            None => other.clone(),
                        };
                        map.insert(key, fixed);
                    } else if ta == Some("Integer") && tb == Some("Float") {
                        // the Float line stays
                    } else if ta == Some("Float") && tb == Some("Integer") {
                        // htsjdk only warns here: the Integer line stays
                    } else {
                        return Err(format!("Incompatible header types, collision between these two types: {} {}", &line[2..], &other[2..]).into());
                    }
                }
            }
            // anything else: the line already in the map stays
        }
    }
    let mut out = vec![if v43 { "##fileformat=VCFv4.3".to_string() } else { "##fileformat=VCFv4.2".to_string() }];
    out.extend(order.iter().map(|k| map[k].clone()));
    Ok(out)
}

/// `java.util.PriorityQueue` (a binary heap with the JDK's sift procedures), so that records that compare equal
/// leave the queue in the order htsjdk's `MergingIterator` gives them.
pub struct JavaPriorityQueue<T> {
    q: Vec<T>,
}

impl<T> JavaPriorityQueue<T> {
    pub fn new() -> Self {
        JavaPriorityQueue { q: Vec::new() }
    }
    pub fn is_empty(&self) -> bool {
        self.q.is_empty()
    }
    pub fn peek(&self) -> Option<&T> {
        self.q.first()
    }
    pub fn offer(&mut self, e: T, cmp: &dyn Fn(&T, &T) -> std::cmp::Ordering) {
        self.q.push(e);
        let mut k = self.q.len() - 1;
        while k > 0 {
            let parent = (k - 1) >> 1;
            if cmp(&self.q[k], &self.q[parent]) != std::cmp::Ordering::Less {
                break;
            }
            self.q.swap(k, parent);
            k = parent;
        }
    }
    pub fn poll(&mut self, cmp: &dyn Fn(&T, &T) -> std::cmp::Ordering) -> Option<T> {
        if self.q.is_empty() {
            return None;
        }
        let last = self.q.len() - 1;
        self.q.swap(0, last);
        let result = self.q.pop();
        let n = self.q.len();
        let mut k = 0;
        let half = n >> 1;
        while k < half {
            let mut child = 2 * k + 1;
            let right = child + 1;
            if right < n && cmp(&self.q[child], &self.q[right]) == std::cmp::Ordering::Greater {
                child = right;
            }
            if cmp(&self.q[k], &self.q[child]) != std::cmp::Ordering::Greater {
                break;
            }
            self.q.swap(k, child);
            k = child;
        }
        result
    }
}

impl<T> Default for JavaPriorityQueue<T> {
    fn default() -> Self {
        Self::new()
    }
}

/// `@SQ` names, lengths and assemblies of a `.dict` / SAM header text file.
pub fn read_dict_file(path: &Path) -> Res<Vec<(String, i64, Option<String>)>> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut out = Vec::new();
    for l in text.lines().filter(|l| l.starts_with("@SQ")) {
        let f = |k: &str| l.split('\t').find_map(|x| x.strip_prefix(k));
        if let (Some(n), Some(len)) = (f("SN:"), f("LN:").and_then(|x| x.parse::<i64>().ok())) {
            out.push((n.to_string(), len, f("AS:").map(str::to_string)));
        }
    }
    Ok(out)
}

/// The `##contig` lines htsjdk writes for a sequence dictionary (`VCFHeader.setSequenceDictionary`).
pub fn contig_lines_of(dict: &[(String, i64, Option<String>)]) -> Vec<String> {
    dict.iter().map(|(n, len, asm)| match asm { Some(a) => format!("##contig=<ID={n},length={len},assembly={a}>"), None => format!("##contig=<ID={n},length={len}>") }).collect()
}

const SEQ_DICT_REQUIRED: &str = "A sequence dictionary must be available (either through the input file or by setting it explicitly).";

/// Runs the tool; returns the number of records written.
pub fn run_merge_vcfs(a: &MergeArgs) -> Res<usize> {
    let paths = unroll_paths(&a.inputs)?;
    if paths.is_empty() {
        return Err("MergeVcfs: at least one INPUT is required".into());
    }
    let dict_arg = match &a.sequence_dictionary {
        Some(p) => Some(read_dict_file(p)?),
        None => None,
    };
    let mut streams: Vec<VcfStream> = Vec::with_capacity(paths.len());
    let mut contig_index: Option<HashMap<String, usize>> = None;
    let mut index_dict: Option<Vec<(String, i64)>> = dict_arg.as_ref().map(|d| d.iter().map(|(n, l, _)| (n.clone(), *l)).collect());
    let mut samples: Vec<String> = Vec::new();
    let mut headers: Vec<Vec<String>> = Vec::new();
    for p in &paths {
        let mut s = VcfStream::open(p)?;
        if !s.header.meta_lines.iter().any(|l| l.starts_with("##contig=")) {
            match &dict_arg {
                None => return Err(SEQ_DICT_REQUIRED.into()),
                Some(d) => s.header.meta_lines.extend(contig_lines_of(d)),
            }
        }
        let contigs = crate::vcfrt::contig_dictionary(&s.header.meta_lines);
        match &contig_index {
            None => contig_index = Some(contigs.iter().enumerate().map(|(i, (n, _))| (n.clone(), i)).collect()),
            Some(idx) => {
                if contigs.iter().enumerate().any(|(i, (n, _))| idx.get(n) != Some(&i)) {
                    return Err(format!("The contig entries in input path {} are not compatible with the others.", absolute(Path::new(p)).display()).into());
                }
            }
        }
        if index_dict.is_none() {
            index_dict = Some(contigs.iter().map(|(n, l)| (n.clone(), l.unwrap_or(0))).collect());
        }
        // `VCFHeader.getSampleNamesInOrder`: the sorted names
        let sorted: Vec<String> = crate::vcfrt::sorted_sample_order(&s.header.samples).into_iter().map(|i| s.header.samples[i].clone()).collect();
        if headers.is_empty() {
            samples = sorted;
        } else if samples != sorted {
            return Err(format!("Input path {} has sample entries that don't match the other files.", absolute(Path::new(p)).display()).into());
        }
        let mut lines = s.header.meta_lines.clone();
        if headers.is_empty() {
            lines.extend(a.comments.iter().map(|c| format!("##MergeVcfs.comment={c}")));
        }
        headers.push(lines);
        streams.push(s);
    }
    let contig_index = contig_index.unwrap();
    let merged = merged_sorted_header(&smart_merge_headers(&headers)?, &[], &[]);
    let mut out_header = VcfHeader { meta_lines: merged.clone(), samples: samples.clone(), ..Default::default() };
    for l in &merged {
        out_header.parse_info_line(l);
    }
    let has_filter_line = |name: &str| merged.iter().any(|l| l.starts_with("##FILTER=<") && header_line_id(l) == Some(name));

    let mut w = crate::vcf_index::create_vcf(&a.output, false).map_err(|e| format!("{}: {e}", a.output.display()))?;
    for l in &merged {
        writeln!(w, "{l}")?;
    }
    let mut chrom = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO".to_string();
    if !samples.is_empty() {
        chrom.push_str("\tFORMAT\t");
        chrom.push_str(&samples.join("\t"));
    }
    writeln!(w, "{chrom}")?;

    // MergingIterator: a priority queue of the inputs, ordered by their next record (contig index, start)
    struct Head {
        stream: usize,
        key: (usize, i64),
        rec: Record,
    }
    let key_of = |r: &Record, path: &str| -> Res<(usize, i64)> {
        let c = contig_index.get(&r.contig).ok_or_else(|| format!("{path}: contig {} of the record at {}:{} is not in the sequence dictionary", r.contig, r.contig, r.pos))?;
        Ok((*c, r.pos))
    };
    let cmp = |x: &Head, y: &Head| x.key.cmp(&y.key);
    let mut queue: JavaPriorityQueue<Head> = JavaPriorityQueue::new();
    for (i, s) in streams.iter_mut().enumerate() {
        if let Some(rec) = s.next_record()? {
            queue.offer(Head { stream: i, key: key_of(&rec, &s.path)?, rec }, &cmp);
        }
    }
    let mut last: Option<(usize, i64)> = None;
    let mut n = 0usize;
    while let Some(head) = queue.poll(&cmp) {
        let s = &mut streams[head.stream];
        if let Some(rec) = s.next_record()? {
            queue.offer(Head { stream: head.stream, key: key_of(&rec, &s.path)?, rec }, &cmp);
        }
        if last.is_some_and(|l| l > head.key) {
            return Err("The elements of the input Iterators are not sorted according to the comparator htsjdk.variant.variantcontext.VariantContextComparator".into());
        }
        last = Some(head.key);
        // the writer requires complete headers (Picard does not allow missing fields)
        for (k, _) in &head.rec.info {
            if !out_header.info.contains_key(k) {
                return Err(format!("Key {k} found in VariantContext field INFO at {}:{} but this key isn't defined in the VCFHeader.  We require all VCFs to have complete VCF headers by default.", head.rec.contig, head.rec.pos).into());
            }
        }
        if let Some(f) = crate::vcfrt::decode_filters(&head.rec.cols[6]) {
            if let Some(name) = f.iter().find(|name| !has_filter_line(name)) {
                return Err(format!("Key {name} found in VariantContext field FILTER at {}:{} but this key isn't defined in the VCFHeader.  We require all VCFs to have complete VCF headers by default.", head.rec.contig, head.rec.pos).into());
            }
        }
        let file_samples = &streams[head.stream].header.samples;
        let mut site = crate::vcfrt::Site::from_record(&head.rec, file_samples)?;
        site.reorder_samples(&crate::vcfrt::sorted_sample_order(file_samples));
        writeln!(w, "{}", site.to_line(&out_header.info)?)?;
        n += 1;
    }
    w.flush()?;
    drop(w);
    if a.create_index && index_dict.is_none() {
        return Err(format!("Index creation failed. {SEQ_DICT_REQUIRED}").into());
    }
    crate::vcf_index::finish_vcf_output_with_dict(&a.output, a.create_index, a.create_md5, index_dict.as_deref(), None)?;
    let _ = java_cmp;
    Ok(n)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn priority_queue_matches_java_for_ties() {
        // java.util.PriorityQueue with elements (key, id): offers (1,a) (1,b) (1,c), then polls
        let cmp = |x: &(i32, char), y: &(i32, char)| x.0.cmp(&y.0);
        let mut q = JavaPriorityQueue::new();
        for e in [(1, 'a'), (1, 'b'), (1, 'c')] {
            q.offer(e, &cmp);
        }
        let mut out = Vec::new();
        while let Some(e) = q.poll(&cmp) {
            out.push(e.1);
        }
        assert_eq!(out, vec!['a', 'c', 'b']);
    }

    #[test]
    fn header_fields() {
        let f = structured_fields("##INFO=<ID=AS_SB_TABLE,Number=1,Type=String,Description=\"a, \\\"b\\\" c\">");
        assert_eq!(field(&f, "ID"), Some("AS_SB_TABLE"));
        assert_eq!(field(&f, "Number"), Some("1"));
        assert_eq!(field(&f, "Description"), Some("a, \\\"b\\\" c"));
        let merged = smart_merge_headers(&[
            vec!["##fileformat=VCFv4.2".into(), "##source=A".into(), "##INFO=<ID=X,Number=1,Type=Integer,Description=\"x\">".into()],
            vec!["##fileformat=VCFv4.2".into(), "##source=B".into(), "##INFO=<ID=X,Number=2,Type=Integer,Description=\"x\">".into(), "##FILTER=<ID=f,Description=\"d\">".into()],
        ])
        .unwrap();
        assert_eq!(merged, vec!["##fileformat=VCFv4.2", "##INFO=<ID=X,Number=.,Type=Integer,Description=\"x\">", "##source=A", "##FILTER=<ID=f,Description=\"d\">"]);
        let one = smart_merge_headers(&[vec!["##GATKCommandLine=<ID=Mutect2,CommandLine=\"a\">".into(), "##GATKCommandLine=<ID=FilterMutectCalls,CommandLine=\"b\">".into()]]).unwrap();
        assert_eq!(one, vec!["##fileformat=VCFv4.2", "##GATKCommandLine=<ID=FilterMutectCalls,CommandLine=\"b\">"]);
    }
}

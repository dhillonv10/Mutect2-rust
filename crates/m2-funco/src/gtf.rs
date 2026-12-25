//! `GencodeGtfCodec` / `AbstractGtfCodec`: a GENCODE GTF as genes with their transcripts, exons (with CDS, start
//! and stop codon) and UTRs. Genes are indexed per contig and decoded when first needed.

use crate::{FErr, FRes};
use std::collections::HashMap;
use std::path::Path;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Iv {
    pub start: i64,
    pub end: i64,
}

impl Iv {
    pub fn contains(&self, start: i64, end: i64) -> bool {
        self.start <= start && self.end >= end
    }
    pub fn overlaps(&self, start: i64, end: i64) -> bool {
        self.start <= end && start <= self.end
    }
    pub fn len(&self) -> i64 {
        self.end - self.start + 1
    }
    pub fn is_empty(&self) -> bool {
        self.end < self.start
    }
}

#[derive(Clone, Debug)]
pub struct Exon {
    pub iv: Iv,
    pub number: i32,
    pub cds: Option<Iv>,
    pub start_codon: Option<Iv>,
    pub stop_codon: Option<Iv>,
}

#[derive(Clone, Debug)]
pub struct Transcript {
    pub contig: String,
    pub iv: Iv,
    pub negative: bool,
    pub id: String,
    pub gene_name: String,
    pub gene_type: String,
    pub transcript_type: Option<String>,
    pub level: Option<String>,
    /// the values of the `tag` attributes, in file order
    pub tags: Vec<String>,
    /// sorted by exon number (stable), as `getSortedCdsAndStartStopPositions` leaves them
    pub exons: Vec<Exon>,
    pub utrs: Vec<Iv>,
}

#[derive(Clone, Debug)]
pub struct Gene {
    pub iv: Iv,
    pub transcripts: Vec<Transcript>,
}

struct Line<'a> {
    contig: &'a str,
    source: &'a str,
    kind: Kind,
    iv: Iv,
    negative: bool,
    attrs: Attrs,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    Gene,
    Transcript,
    Selenocysteine,
    Exon,
    Cds,
    StartCodon,
    StopCodon,
    Utr,
}

#[derive(Default)]
struct Attrs {
    gene_id: Option<String>,
    transcript_id: Option<String>,
    gene_type: Option<String>,
    gene_status: Option<String>,
    gene_name: Option<String>,
    transcript_type: Option<String>,
    transcript_status: Option<String>,
    transcript_name: Option<String>,
    exon_number: i32,
    exon_id: Option<String>,
    level: Option<String>,
    tags: Vec<String>,
}

fn malformed(m: String) -> FErr {
    FErr::Fatal(format!("A USER ERROR has occurred: {m}"))
}

fn parse_line(line: &str, line_no: usize) -> FRes<Line<'_>> {
    let f: Vec<&str> = line.split('\t').collect();
    if f.len() != 9 {
        return Err(malformed(format!("Found an invalid number of columns in the given GTF file on line {line_no} - Given: {} Expected: 9 : {line}", f.len())));
    }
    let kind = match f[2].to_ascii_lowercase().as_str() {
        "gene" => Kind::Gene,
        "transcript" => Kind::Transcript,
        "selenocysteine" => Kind::Selenocysteine,
        "exon" => Kind::Exon,
        "cds" => Kind::Cds,
        "start_codon" => Kind::StartCodon,
        "stop_codon" => Kind::StopCodon,
        "utr" => Kind::Utr,
        _ => return Err(FErr::Fatal(format!("java.lang.IllegalArgumentException: Unexpected value: {}", f[2]))),
    };
    let num = |s: &str| s.parse::<i64>().map_err(|_| malformed("Cannot read integer value for start/end position!".to_string()));
    let iv = Iv { start: num(f[3])?, end: num(f[4])? };
    let negative = match f[6] {
        "+" => false,
        "-" => true,
        s => return Err(FErr::Fatal(format!("java.lang.IllegalArgumentException: Unexpected value: {s}"))),
    };
    if !matches!(f[7], "0" | "1" | "2" | ".") {
        return Err(FErr::Fatal(format!("java.lang.IllegalArgumentException: Unexpected value: {}", f[7])));
    }
    let mut a = Attrs { exon_number: -1, ..Default::default() };
    for extra in f[8].split(';') {
        let t = extra.trim();
        if t.is_empty() {
            continue;
        }
        let Some(sp) = t.find(' ') else { return Err(malformed(format!("Extraneous optional field data - not in a key/value pair: {extra}"))) };
        let name = t[..sp].trim();
        let value = t[sp + 1..].trim().replace('"', "");
        if value.contains(' ') {
            return Err(malformed(format!("Expected a key/value pair but found several values {name}/{value}")));
        }
        match name {
            "gene_id" => a.gene_id = Some(value),
            "transcript_id" => a.transcript_id = Some(value),
            "gene_type" | "gene_biotype" => a.gene_type = Some(value),
            "gene_status" => a.gene_status = Some(value),
            "gene_name" => a.gene_name = Some(value),
            "transcript_type" | "transcript_biotype" => a.transcript_type = Some(value),
            "transcript_status" => a.transcript_status = Some(value),
            "transcript_name" => a.transcript_name = Some(value),
            "exon_number" => a.exon_number = value.parse().map_err(|_| malformed(format!("Could not convert field value into integer: {value}")))?,
            "exon_id" => a.exon_id = Some(value),
            "level" => a.level = Some(value),
            "tag" => a.tags.push(value),
            _ => {}
        }
    }
    Ok(Line { contig: f[0], source: f[1], kind, iv, negative, attrs: a })
}

pub struct Gtf {
    text: Vec<u8>,
    /// GENCODE version of the header
    pub version: i32,
    /// per contig: (gene start, gene end, byte offset of the gene line, byte offset after its last line, line number)
    genes: HashMap<String, Vec<(i64, i64, usize, usize, usize)>>,
    decoded: HashMap<(String, usize), std::rc::Rc<Gene>>,
}

impl Gtf {
    pub fn open(path: &Path) -> FRes<Gtf> {
        let fname = path.file_name().map(|s| s.to_string_lossy().to_lowercase()).unwrap_or_default();
        let text = std::fs::read(path).map_err(|e| FErr::Fatal(format!("{}: {e}", path.display())))?;
        let mut header: Vec<&str> = Vec::new();
        let mut pos = 0;
        let next_line = |pos: usize| -> Option<(usize, usize)> {
            if pos >= text.len() {
                return None;
            }
            let end = text[pos..].iter().position(|&b| b == b'\n').map(|i| pos + i).unwrap_or(text.len());
            Some((end, (end + 1).min(text.len())))
        };
        let as_str = |a: usize, b: usize| std::str::from_utf8(&text[a..b]).map(|s| s.trim_end_matches('\r')).map_err(|_| FErr::Fatal(format!("{}: not UTF-8 text", path.display())));
        while let Some((end, next)) = next_line(pos) {
            let l = as_str(pos, end)?;
            if !l.starts_with("##") {
                break;
            }
            header.push(l);
            pos = next;
        }
        let is_gencode = fname.starts_with("gencode") && fname.ends_with(".gtf");
        let version = Self::validate_header(&header);
        let version = match (is_gencode, version) {
            (true, Ok(v)) => v,
            (true, Err(e)) => return Err(malformed(format!("{e} ({}; GTF files that are not GENCODE files, such as Ensembl GTFs, are not ported)", path.display()))),
            (false, _) => return Err(malformed(format!("Cannot read {} because no suitable codecs found (only GENCODE GTF files, named gencode*.gtf, are ported)", path.display()))),
        };
        // index the gene lines
        let mut genes: HashMap<String, Vec<(i64, i64, usize, usize, usize)>> = HashMap::new();
        let mut line_no = header.len() + 1;
        let mut open: Option<(String, i64, i64, usize, usize)> = None;
        while let Some((end, next)) = next_line(pos) {
            let line = &text[pos..end];
            if !line.starts_with(b"##") {
                // column 3
                let mut it = line.split(|&b| b == b'\t');
                let (c0, _c1, c2, c3, c4) = (it.next(), it.next(), it.next(), it.next(), it.next());
                if c2.is_some_and(|k| k.eq_ignore_ascii_case(b"gene")) {
                    if let Some((contig, s, e, at, ln)) = open.take() {
                        genes.entry(contig).or_default().push((s, e, at, pos, ln));
                    }
                    let n = |c: Option<&[u8]>| c.and_then(|c| std::str::from_utf8(c).ok()).and_then(|s| s.parse::<i64>().ok());
                    let (Some(s), Some(e)) = (n(c3), n(c4)) else { return Err(malformed("Cannot read integer value for start/end position!".to_string())) };
                    open = Some((String::from_utf8_lossy(c0.unwrap_or_default()).into_owned(), s, e, pos, line_no));
                }
                line_no += 1;
            }
            pos = next;
        }
        if let Some((contig, s, e, at, ln)) = open.take() {
            genes.entry(contig).or_default().push((s, e, at, text.len(), ln));
        }
        Ok(Gtf { text, version, genes, decoded: HashMap::new() })
    }

    /// `GencodeGtfCodec.validateHeader`: five `##` lines; returns the version.
    fn validate_header(header: &[&str]) -> Result<i32, String> {
        if header.len() != 5 {
            return Err(format!("GENCODE GTF Header is of unexpected length: {} != 5", header.len()));
        }
        if !header[0].starts_with("##description:") {
            return Err(format!("GENCODE GTF Header line 1 does not contain expected information (##description:): {}", header[0]));
        }
        let Some(at) = header[0].find("version ") else { return Err(format!("GENCODE GTF Header line 1 does not contain version specification: {}", header[0])) };
        let digits: String = header[0][at + 8..].chars().take_while(|c| c.is_ascii_digit()).collect();
        let Ok(version) = digits.parse::<i32>() else { return Err(format!("GENCODE GTF Header line 1 does not contain a recognizable version number: {}", header[0])) };
        if version < 19 {
            return Err(format!("GENCODE GTF Header line 1 has an out-of-date (< v19 version number ({version}): {}", header[0]));
        }
        for (i, start) in [(1, "##provider: GENCODE"), (2, "##contact: gencode"), (3, "##format: gtf"), (4, "##date:")] {
            if !header[i].starts_with(start) {
                return Err(format!("GENCODE GTF Header line {} does not contain expected information ({start}): {}", i + 1, header[i]));
            }
        }
        Ok(version)
    }

    /// The genes overlapping the interval, in file order.
    pub fn query(&mut self, contig: &str, start: i64, end: i64) -> FRes<Vec<std::rc::Rc<Gene>>> {
        let Some(list) = self.genes.get(contig) else { return Ok(Vec::new()) };
        let hits: Vec<(usize, usize, usize, usize)> = list.iter().enumerate().filter(|(_, g)| g.0 <= end && start <= g.1).map(|(i, g)| (i, g.2, g.3, g.4)).collect();
        let mut out = Vec::with_capacity(hits.len());
        for (i, a, b, line_no) in hits {
            let key = (contig.to_string(), i);
            if let Some(g) = self.decoded.get(&key) {
                out.push(g.clone());
                continue;
            }
            let g = std::rc::Rc::new(self.decode_gene(a, b, line_no)?);
            self.decoded.insert(key, g.clone());
            out.push(g);
        }
        Ok(out)
    }

    /// `AbstractGtfCodec.decode` for the lines of one gene.
    fn decode_gene(&self, a: usize, b: usize, first_line: usize) -> FRes<Gene> {
        let text = std::str::from_utf8(&self.text[a..b]).map_err(|_| FErr::Fatal("GTF: not UTF-8 text".to_string()))?;
        let mut gene: Option<Gene> = None;
        let mut transcript: Option<Transcript> = None;
        let mut exons: Vec<Exon> = Vec::new();
        let mut leaves: Vec<(Kind, Iv)> = Vec::new();
        fn aggregate(gene: &mut Gene, transcript: &mut Option<Transcript>, exons: &mut Vec<Exon>, leaves: &mut Vec<(Kind, Iv)>) -> FRes<()> {
            let Some(mut t) = transcript.take() else { return Err(FErr::Fatal("java.lang.NullPointerException: GTF gene without a transcript".to_string())) };
            for mut exon in exons.drain(..) {
                let mut i = 0;
                while i < leaves.len() {
                    let (kind, iv) = leaves[i];
                    if exon.iv.contains(iv.start, iv.end) {
                        match kind {
                            Kind::Cds => exon.cds = Some(iv),
                            Kind::StartCodon => exon.start_codon = Some(iv),
                            Kind::StopCodon => exon.stop_codon = Some(iv),
                            Kind::Utr => t.utrs.push(iv),
                            _ => {}
                        }
                        leaves.remove(i);
                    } else {
                        i += 1;
                    }
                }
                t.exons.push(exon);
            }
            leaves.clear();
            t.exons.sort_by_key(|e| e.number);
            gene.transcripts.push(t);
            Ok(())
        }
        let mut line_no = first_line;
        for raw in text.lines() {
            let raw = raw.trim_end_matches('\r');
            if raw.starts_with("##") {
                continue;
            }
            let l = parse_line(raw, line_no)?;
            line_no += 1;
            match l.kind {
                Kind::Gene => {
                    // GencodeGtfCodec.validateGencodeGtfFeature on the gene
                    let a = &l.attrs;
                    let mut ok = a.gene_id.is_some() && a.gene_type.is_some() && a.gene_name.is_some();
                    if self.version < 26 {
                        ok &= a.gene_status.is_some() && a.transcript_status.is_some();
                    }
                    if self.version < 21 {
                        ok &= a.transcript_id.is_some() && a.transcript_type.is_some() && a.transcript_name.is_some();
                    }
                    ok &= l.source == "ENSEMBL" || l.source == "HAVANA";
                    if !ok {
                        return Err(malformed(format!("Decoded feature is not valid: {raw}")));
                    }
                    gene = Some(Gene { iv: l.iv, transcripts: Vec::new() });
                }
                Kind::Transcript => {
                    let Some(g) = gene.as_mut() else { return Err(FErr::Fatal("GTF transcript line before a gene line".to_string())) };
                    if transcript.is_some() {
                        aggregate(g, &mut transcript, &mut exons, &mut leaves)?;
                    }
                    let a = l.attrs;
                    transcript = Some(Transcript {
                        contig: l.contig.to_string(),
                        iv: l.iv,
                        negative: l.negative,
                        id: a.transcript_id.unwrap_or_default(),
                        gene_name: a.gene_name.unwrap_or_default(),
                        gene_type: a.gene_type.unwrap_or_default(),
                        transcript_type: a.transcript_type,
                        level: a.level,
                        tags: a.tags,
                        exons: Vec::new(),
                        utrs: Vec::new(),
                    });
                }
                Kind::Exon => exons.push(Exon { iv: l.iv, number: l.attrs.exon_number, cds: None, start_codon: None, stop_codon: None }),
                k => leaves.push((k, l.iv)),
            }
        }
        let Some(mut g) = gene else { return Err(FErr::Fatal("GTF: no gene line".to_string())) };
        aggregate(&mut g, &mut transcript, &mut exons, &mut leaves)?;
        Ok(g)
    }
}

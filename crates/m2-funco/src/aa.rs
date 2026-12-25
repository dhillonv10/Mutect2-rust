//! `AminoAcid` and the codon tables of `FuncotatorUtils`.

/// (letter, codons) in the order of the Java enum; IUPAC codons included as there.
const TABLE: &[(char, &[&str])] = &[
    ('A', &["GCA", "GCC", "GCG", "GCT", "GCN"]),
    ('R', &["AGA", "AGG", "CGA", "CGC", "CGG", "CGT", "CGN", "AGR", "CGY", "MGR"]),
    ('N', &["AAC", "AAT", "AAY"]),
    ('D', &["GAT", "GAC", "GAY"]),
    ('C', &["TGC", "TGT", "TGY"]),
    ('E', &["GAA", "GAG", "GAR"]),
    ('Q', &["CAA", "CAG", "CAR"]),
    ('G', &["GGA", "GGC", "GGG", "GGT", "GGN"]),
    ('H', &["CAC", "CAT", "CAY"]),
    ('I', &["ATA", "ATC", "ATT", "ATH"]),
    ('L', &["CTA", "CTC", "CTG", "CTT", "TTA", "TTG", "CTN", "CTY", "TTR", "YTR"]),
    ('K', &["AAA", "AAG", "AAR"]),
    ('M', &["ATG"]),
    ('F', &["TTC", "TTT", "TTY"]),
    ('P', &["CCA", "CCC", "CCG", "CCT", "CCN"]),
    ('S', &["AGC", "AGT", "TCA", "TCC", "TCG", "TCT", "TCN", "AGY"]),
    ('*', &["TAA", "TAG", "TGA", "TRA", "TAR"]),
    ('T', &["ACA", "ACC", "ACG", "ACT", "ACN"]),
    ('W', &["TGG"]),
    ('Y', &["TAC", "TAT", "TAY"]),
    ('V', &["GTA", "GTC", "GTG", "GTT", "GTN"]),
];

pub const STOP: char = '*';
pub const METHIONINE: char = 'M';
pub const UNDECODABLE: char = '?';

/// `FuncotatorUtils.getEukaryoticAminoAcidByCodon`: the letter of the amino acid, `None` if the codon is unknown.
pub fn eukaryotic(codon: &str) -> Option<char> {
    // the 64 codons of A, C, G and T, looked up once in the table
    static FAST: std::sync::OnceLock<[Option<char>; 64]> = std::sync::OnceLock::new();
    let base = |b: u8| match b.to_ascii_uppercase() {
        b'A' => Some(0usize),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    };
    if let [a, b, c] = codon.as_bytes() {
        if let (Some(a), Some(b), Some(c)) = (base(*a), base(*b), base(*c)) {
            let fast = FAST.get_or_init(|| {
                let mut t = [None; 64];
                for (i, slot) in t.iter_mut().enumerate() {
                    let codon: String = [i >> 4, (i >> 2) & 3, i & 3].iter().map(|x| b"ACGT"[*x] as char).collect();
                    *slot = slow(&codon);
                }
                t
            });
            return fast[a << 4 | b << 2 | c];
        }
    }
    slow(codon)
}

fn slow(codon: &str) -> Option<char> {
    let up = codon.to_ascii_uppercase();
    TABLE.iter().find(|(_, codons)| codons.contains(&up.as_str())).map(|(l, _)| *l)
}

/// `FuncotatorUtils.getMitochondrialAminoAcidByCodon(codon)` (not the first codon, genus unspecified).
pub fn mitochondrial(codon: &str) -> Option<char> {
    let up = codon.replace(['U', 'u'], "T").to_ascii_uppercase();
    match up.as_str() {
        "ATA" => Some('M'),
        "AGA" | "AGG" | "AGR" => Some('*'),
        "TGA" => Some('W'),
        _ => eukaryotic(&up),
    }
}

/// `FuncotatorUtils.createAminoAcidSequence` / `createMitochondrialAminoAcidSequence` (the warnings are not printed).
pub fn protein(coding: &str, mito: bool) -> String {
    let n = coding.len() / 3 * 3;
    let mut s = String::with_capacity(n / 3);
    let mut i = 0;
    while i < n {
        let c = &coding[i..i + 3];
        s.push(if mito { mitochondrial(c) } else { eukaryotic(c) }.unwrap_or(UNDECODABLE));
        i += 3;
    }
    s
}

//! The JEXL expressions of `VariantFiltration` and `SelectVariants` (`--filter-expression`,
//! `--genotype-filter-expression`, `-select`), evaluated as commons-jexl 2.1.1 does for htsjdk's
//! `VariantJEXLContext` / `GenotypeJEXLContext`.
//!
//! Supported: integer, decimal, string, boolean and `null` literals; the variables of the two contexts (INFO keys,
//! `CHROM POS TYPE QUAL N_ALLELES FILTER homRefCount hetCount homVarCount`, filter names, and for genotypes FORMAT
//! keys, `GT GQ FT isHom isHomRef isHet isHomVar isCalled isNoCall isMixed isAvailable isPassFT`); comparisons
//! (`== != < <= > >=`, `eq ne lt le gt ge`); arithmetic (`+ - * / %`, `div mod`); `&& || !` (`and or not`);
//! parentheses; element access (`AD[1]`, `AD.1`); and a set of methods on `vc`, `g` and `vc.getGenotype(..)` (see
//! [`VC_METHODS`] and [`GENOTYPE_METHODS`]).
//!
//! Not supported (an error names the construct): `=~` / `!~`, the ternary operator, `empty()` / `size()`, bitwise
//! operators, assignments, map / array literals, `new`, any other method or Java class access, and `ALLELES`.

use crate::vcfrt::{Geno, Site};
use m2_filter::vcf::is_symbolic;

#[derive(Clone, Debug, PartialEq)]
pub enum Val {
    Null,
    Bool(bool),
    /// Integer / Long
    Int(i64),
    /// Float / Double
    Dbl(f64),
    Str(String),
    List(Vec<Val>),
    /// the variant (`vc`)
    Vc,
    /// a genotype (`g`, `vc.getGenotype(..)`): its sample index
    Genotype(usize),
}

#[derive(Clone, Debug)]
pub enum Expr {
    Lit(Val),
    Var(String),
    Not(Box<Expr>),
    Neg(Box<Expr>),
    And(Box<Expr>, Box<Expr>),
    Or(Box<Expr>, Box<Expr>),
    Cmp(&'static str, Box<Expr>, Box<Expr>),
    Arith(char, Box<Expr>, Box<Expr>),
    Call(Box<Expr>, String, Vec<Expr>),
    Index(Box<Expr>, Box<Expr>),
}

/// How an evaluation ends when it does not produce a value.
#[derive(Clone, Debug, PartialEq)]
pub enum Fail {
    /// `JexlException.Variable`: an undefined variable. htsjdk applies the missing-value treatment.
    UndefinedVariable(String),
    /// any other `JexlException` (an `ArithmeticException` inside JEXL): with a silent engine (VariantFiltration)
    /// the expression evaluates to null and the missing-value treatment applies; otherwise htsjdk throws
    /// `IllegalArgumentException("Invalid JEXL expression detected for ...")`.
    Jexl(String),
    /// an exception JEXL does not catch (`NumberFormatException`, `ClassCastException`): GATK stops.
    Crash(String),
}

pub const VC_METHODS: &[&str] = &[
    "isSNP", "isIndel", "isMNP", "isSymbolic", "isMixed", "isBiallelic", "isVariant", "isPolymorphicInSamples", "isFiltered", "isNotFiltered", "isSimpleInsertion", "isSimpleDeletion", "isSimpleIndel",
    "isComplexIndel", "getStart", "getEnd", "getContig", "getChr", "getID", "hasID", "getNAlleles", "getNSamples", "getType", "getPhredScaledQual", "hasLog10PError", "getAttribute", "hasAttribute",
    "getAttributeAsInt", "getAttributeAsDouble", "getAttributeAsString", "getGenotype", "getHomRefCount", "getHetCount", "getHomVarCount", "getNoCallCount", "getCalledChrCount", "hasGenotypes",
];

pub const GENOTYPE_METHODS: &[&str] = &[
    "getDP", "getGQ", "getAD", "getPL", "hasDP", "hasGQ", "hasAD", "hasPL", "isHet", "isHom", "isHomRef", "isHomVar", "isCalled", "isNoCall", "isMixed", "isAvailable", "isFiltered", "isPhased",
    "getPloidy", "getType", "getFilters", "getSampleName", "getGenotypeString", "getAnyAttribute", "getExtendedAttribute", "hasAnyAttribute", "hasExtendedAttribute",
];

#[derive(Clone, Debug, PartialEq)]
enum Tok {
    Id(String),
    Lit(Val),
    Op(&'static str),
    LP,
    RP,
    LB,
    RB,
    Dot,
    Comma,
}

fn unsupported(what: &str, s: &str) -> String {
    format!("unsupported JEXL in expression '{s}': {what} (see `mutect2-rs VariantFiltration --help` for the supported subset)")
}

fn lex(s: &str) -> Result<Vec<Tok>, String> {
    let b: Vec<char> = s.chars().collect();
    let mut i = 0;
    let mut out = Vec::new();
    while i < b.len() {
        let c = b[i];
        if c.is_whitespace() {
            i += 1;
            continue;
        }
        if c == '\'' || c == '"' {
            let mut j = i + 1;
            let mut t = String::new();
            while j < b.len() && b[j] != c {
                if b[j] == '\\' && j + 1 < b.len() {
                    j += 1;
                }
                t.push(b[j]);
                j += 1;
            }
            if j >= b.len() {
                return Err(format!("Invalid JEXL expression (unterminated string): {s}"));
            }
            out.push(Tok::Lit(Val::Str(t)));
            i = j + 1;
            continue;
        }
        let after_dot = matches!(out.last(), Some(Tok::Dot));
        if c.is_ascii_digit() {
            let mut j = i;
            while j < b.len() && b[j].is_ascii_digit() {
                j += 1;
            }
            let mut real = false;
            let mut radix = 10;
            // a number after a dot is an element index (`AD.1`)
            if !after_dot {
                if j + 1 < b.len() && b[j] == '.' && b[j + 1].is_ascii_digit() {
                    real = true;
                    j += 1;
                    while j < b.len() && b[j].is_ascii_digit() {
                        j += 1;
                    }
                    // an exponent only after a fraction (`1e2` is not a JEXL 2 literal)
                    if j < b.len() && (b[j] == 'e' || b[j] == 'E') {
                        let mut k = j + 1;
                        if k < b.len() && (b[k] == '+' || b[k] == '-') {
                            k += 1;
                        }
                        if k < b.len() && b[k].is_ascii_digit() {
                            while k < b.len() && b[k].is_ascii_digit() {
                                k += 1;
                            }
                            j = k;
                        }
                    }
                } else if j == i + 1 && b[i] == '0' && j + 1 < b.len() && (b[j] == 'x' || b[j] == 'X') && b[j + 1].is_ascii_hexdigit() {
                    // 0x1F
                    radix = 16;
                    j += 1;
                    while j < b.len() && b[j].is_ascii_hexdigit() {
                        j += 1;
                    }
                } else if j > i + 1 && b[i] == '0' {
                    // a leading zero makes an octal literal; the token ends at the first digit that is not octal
                    radix = 8;
                    j = i + 1;
                    while j < b.len() && ('0'..='7').contains(&b[j]) {
                        j += 1;
                    }
                }
            }
            let t: String = b[i..j].iter().collect();
            let mut suffix = None;
            if j < b.len() && matches!(b[j], 'd' | 'D' | 'f' | 'F' | 'l' | 'L' | 'h' | 'H' | 'b' | 'B') && !(j + 1 < b.len() && (b[j + 1].is_alphanumeric() || b[j + 1] == '_')) {
                suffix = Some(b[j].to_ascii_lowercase());
                j += 1;
            }
            let v = match (real, suffix) {
                (_, Some('h')) | (_, Some('b')) => return Err(unsupported("BigInteger / BigDecimal literals", s)),
                (false, None) | (false, Some('l')) => {
                    let digits = if radix == 16 { &t[2..] } else { t.as_str() };
                    Val::Int(i64::from_str_radix(digits, radix).map_err(|_| format!("Invalid JEXL expression (number {t}): {s}"))?)
                }
                (_, Some('d')) => Val::Dbl(t.parse::<f64>().map_err(|_| format!("Invalid JEXL expression (number {t}): {s}"))?),
                // a decimal literal is a Float; JEXL widens it through its decimal string
                _ => {
                    let f = t.parse::<f32>().map_err(|_| format!("Invalid JEXL expression (number {t}): {s}"))?;
                    Val::Dbl(if f.is_finite() { format!("{f}").parse::<f64>().unwrap() } else { t.parse::<f64>().unwrap_or(f64::INFINITY) })
                }
            };
            out.push(Tok::Lit(v));
            i = j;
            continue;
        }
        if c.is_alphabetic() || c == '_' || c == '$' {
            let mut j = i;
            while j < b.len() && (b[j].is_alphanumeric() || b[j] == '_' || b[j] == '$') {
                j += 1;
            }
            let t: String = b[i..j].iter().collect();
            out.push(if after_dot {
                Tok::Id(t)
            } else {
                match t.as_str() {
                    "true" => Tok::Lit(Val::Bool(true)),
                    "false" => Tok::Lit(Val::Bool(false)),
                    "null" => Tok::Lit(Val::Null),
                    "and" => Tok::Op("&&"),
                    "or" => Tok::Op("||"),
                    "not" => Tok::Op("!"),
                    "eq" => Tok::Op("=="),
                    "ne" => Tok::Op("!="),
                    "lt" => Tok::Op("<"),
                    "le" => Tok::Op("<="),
                    "gt" => Tok::Op(">"),
                    "ge" => Tok::Op(">="),
                    "div" => Tok::Op("/"),
                    "mod" => Tok::Op("%"),
                    "empty" | "size" | "new" | "if" | "else" | "for" | "foreach" | "while" | "var" | "return" => return Err(unsupported(&format!("'{t}'"), s)),
                    _ => Tok::Id(t),
                }
            });
            i = j;
            continue;
        }
        let two: String = b[i..(i + 2).min(b.len())].iter().collect();
        let op = match two.as_str() {
            "==" => Some("=="),
            "!=" => Some("!="),
            "<=" => Some("<="),
            ">=" => Some(">="),
            "&&" => Some("&&"),
            "||" => Some("||"),
            "=~" | "!~" => return Err(unsupported("the regular-expression operators =~ and !~", s)),
            _ => None,
        };
        if let Some(op) = op {
            out.push(Tok::Op(op));
            i += 2;
            continue;
        }
        out.push(match c {
            '<' => Tok::Op("<"),
            '>' => Tok::Op(">"),
            '!' => Tok::Op("!"),
            '+' => Tok::Op("+"),
            '-' => Tok::Op("-"),
            '*' => Tok::Op("*"),
            '/' => Tok::Op("/"),
            '%' => Tok::Op("%"),
            '(' => Tok::LP,
            ')' => Tok::RP,
            '[' => Tok::LB,
            ']' => Tok::RB,
            '.' => Tok::Dot,
            ',' => Tok::Comma,
            _ => return Err(unsupported(&format!("'{c}'"), s)),
        });
        i += 1;
    }
    Ok(out)
}

struct P<'a> {
    t: Vec<Tok>,
    i: usize,
    src: &'a str,
}

impl P<'_> {
    fn peek(&self) -> Option<&Tok> {
        self.t.get(self.i)
    }
    fn op(&mut self, ops: &[&'static str]) -> Option<&'static str> {
        if let Some(Tok::Op(o)) = self.peek() {
            if let Some(m) = ops.iter().find(|x| *x == o) {
                self.i += 1;
                return Some(m);
            }
        }
        None
    }
    fn bad(&self) -> String {
        format!("Invalid JEXL expression: {}", self.src)
    }
    fn or(&mut self) -> Result<Expr, String> {
        let mut l = self.and()?;
        while self.op(&["||"]).is_some() {
            l = Expr::Or(Box::new(l), Box::new(self.and()?));
        }
        Ok(l)
    }
    fn and(&mut self) -> Result<Expr, String> {
        let mut l = self.equality()?;
        while self.op(&["&&"]).is_some() {
            l = Expr::And(Box::new(l), Box::new(self.equality()?));
        }
        Ok(l)
    }
    fn equality(&mut self) -> Result<Expr, String> {
        let l = self.relational()?;
        if let Some(op) = self.op(&["==", "!="]) {
            return Ok(Expr::Cmp(op, Box::new(l), Box::new(self.relational()?)));
        }
        Ok(l)
    }
    fn relational(&mut self) -> Result<Expr, String> {
        let l = self.additive()?;
        if let Some(op) = self.op(&["<", "<=", ">", ">="]) {
            return Ok(Expr::Cmp(op, Box::new(l), Box::new(self.additive()?)));
        }
        Ok(l)
    }
    fn additive(&mut self) -> Result<Expr, String> {
        let mut l = self.multiplicative()?;
        while let Some(op) = self.op(&["+", "-"]) {
            l = Expr::Arith(op.chars().next().unwrap(), Box::new(l), Box::new(self.multiplicative()?));
        }
        Ok(l)
    }
    fn multiplicative(&mut self) -> Result<Expr, String> {
        let mut l = self.unary()?;
        while let Some(op) = self.op(&["*", "/", "%"]) {
            l = Expr::Arith(op.chars().next().unwrap(), Box::new(l), Box::new(self.unary()?));
        }
        Ok(l)
    }
    fn unary(&mut self) -> Result<Expr, String> {
        if self.op(&["!"]).is_some() {
            return Ok(Expr::Not(Box::new(self.unary()?)));
        }
        if self.op(&["-"]).is_some() {
            return Ok(Expr::Neg(Box::new(self.unary()?)));
        }
        self.postfix()
    }
    fn postfix(&mut self) -> Result<Expr, String> {
        let mut e = match self.t.get(self.i).cloned() {
            Some(Tok::LP) => {
                self.i += 1;
                let e = self.or()?;
                if self.peek() != Some(&Tok::RP) {
                    return Err(self.bad());
                }
                self.i += 1;
                e
            }
            Some(Tok::Lit(v)) => {
                self.i += 1;
                Expr::Lit(v)
            }
            Some(Tok::Id(s)) => {
                self.i += 1;
                if self.peek() == Some(&Tok::LP) {
                    return Err(unsupported(&format!("the function {s}()"), self.src));
                }
                Expr::Var(s)
            }
            _ => return Err(self.bad()),
        };
        loop {
            match self.peek() {
                Some(Tok::Dot) => {
                    self.i += 1;
                    match self.t.get(self.i).cloned() {
                        Some(Tok::Lit(Val::Int(n))) => {
                            self.i += 1;
                            e = Expr::Index(Box::new(e), Box::new(Expr::Lit(Val::Int(n))));
                        }
                        Some(Tok::Id(name)) => {
                            self.i += 1;
                            if self.peek() != Some(&Tok::LP) {
                                return Err(unsupported(&format!("property access '.{name}' (write the method call, e.g. vc.getStart())"), self.src));
                            }
                            self.i += 1;
                            let mut args = Vec::new();
                            if self.peek() != Some(&Tok::RP) {
                                loop {
                                    args.push(self.or()?);
                                    if self.peek() == Some(&Tok::Comma) {
                                        self.i += 1;
                                    } else {
                                        break;
                                    }
                                }
                            }
                            if self.peek() != Some(&Tok::RP) {
                                return Err(self.bad());
                            }
                            self.i += 1;
                            e = Expr::Call(Box::new(e), name, args);
                        }
                        _ => return Err(self.bad()),
                    }
                }
                Some(Tok::LB) => {
                    self.i += 1;
                    let idx = self.or()?;
                    if self.peek() != Some(&Tok::RB) {
                        return Err(self.bad());
                    }
                    self.i += 1;
                    e = Expr::Index(Box::new(e), Box::new(idx));
                }
                _ => break,
            }
        }
        Ok(e)
    }
}

/// Parses an expression; `Err` for a syntax error or a construct outside the supported subset.
pub fn parse(s: &str) -> Result<Expr, String> {
    let s = s.trim();
    let mut p = P { t: lex(s)?, i: 0, src: s };
    let e = p.or()?;
    if p.i != p.t.len() {
        return Err(match p.peek() {
            Some(Tok::Op(o)) => unsupported(&format!("'{o}' here (chained comparisons need parentheses)"), s),
            _ => p.bad(),
        });
    }
    e.check(s)?;
    Ok(e)
}

impl Expr {
    /// Rejects methods outside the supported set at parse time.
    fn check(&self, src: &str) -> Result<(), String> {
        match self {
            Expr::Lit(_) => Ok(()),
            Expr::Var(v) => {
                if v == "ALLELES" {
                    return Err(unsupported("the ALLELES variable", src));
                }
                Ok(())
            }
            Expr::Not(e) | Expr::Neg(e) => e.check(src),
            Expr::And(a, b) | Expr::Or(a, b) | Expr::Cmp(_, a, b) | Expr::Arith(_, a, b) | Expr::Index(a, b) => {
                a.check(src)?;
                b.check(src)
            }
            Expr::Call(recv, name, args) => {
                recv.check(src)?;
                for a in args {
                    a.check(src)?;
                }
                if !VC_METHODS.contains(&name.as_str()) && !GENOTYPE_METHODS.contains(&name.as_str()) && !matches!(name.as_str(), "size" | "contains" | "get") {
                    return Err(unsupported(&format!("the method {name}()"), src));
                }
                Ok(())
            }
        }
    }

    /// Whether evaluating the expression can need the decoded genotypes.
    pub fn needs_genotypes(&self) -> bool {
        match self {
            Expr::Lit(_) => false,
            Expr::Var(v) => matches!(v.as_str(), "homRefCount" | "hetCount" | "homVarCount" | "g"),
            Expr::Not(e) | Expr::Neg(e) => e.needs_genotypes(),
            Expr::And(a, b) | Expr::Or(a, b) | Expr::Cmp(_, a, b) | Expr::Arith(_, a, b) | Expr::Index(a, b) => a.needs_genotypes() || b.needs_genotypes(),
            Expr::Call(recv, name, args) => {
                recv.needs_genotypes() || args.iter().any(|a| a.needs_genotypes()) || matches!(name.as_str(), "getGenotype" | "getHomRefCount" | "getHetCount" | "getHomVarCount" | "getNoCallCount" | "getCalledChrCount" | "isPolymorphicInSamples")
            }
        }
    }
}

/// What an expression is evaluated on.
pub struct Ctx<'a> {
    pub site: &'a Site,
    pub samples: &'a [String],
    /// decoded genotypes (empty if the expressions do not need them)
    pub genotypes: &'a [Geno],
    /// the genotype of a `GenotypeJEXLContext`
    pub g: Option<usize>,
    /// set when an expression read the genotypes (htsjdk then decodes them, and writes them re-encoded)
    pub touched: std::cell::Cell<bool>,
}

/// `VariantContext.getType()` as its enum name.
pub fn variant_type_name(alleles: &[String]) -> &'static str {
    if alleles.len() <= 1 {
        return "NO_VARIATION";
    }
    let r = &alleles[0];
    let mut t: Option<&'static str> = None;
    for a in &alleles[1..] {
        let bt = if is_symbolic(a) {
            "SYMBOLIC"
        } else if a.len() == r.len() {
            if a.len() == 1 { "SNP" } else { "MNP" }
        } else {
            "INDEL"
        };
        match t {
            None => t = Some(bt),
            Some(prev) if prev != bt => return "MIXED",
            _ => {}
        }
    }
    t.unwrap_or("NO_VARIATION")
}

/// `Genotype.getType()` as its enum name.
pub fn genotype_type_name(g: &Geno) -> &'static str {
    if g.alleles.is_empty() {
        "UNAVAILABLE"
    } else if g.is_no_call() {
        "NO_CALL"
    } else if g.is_mixed() {
        "MIXED"
    } else if g.is_het() {
        "HET"
    } else if g.is_hom_ref() {
        "HOM_REF"
    } else {
        "HOM_VAR"
    }
}

fn is_simple_indel(alleles: &[String]) -> bool {
    variant_type_name(alleles) == "INDEL" && alleles.len() == 2 && !alleles[0].is_empty() && !alleles[1].is_empty() && alleles[0].as_bytes()[0] == alleles[1].as_bytes()[0] && (alleles[0].len() == 1 || alleles[1].len() == 1)
}

fn java_double_string(d: f64) -> String {
    if d.is_nan() {
        "NaN".to_string()
    } else if d.is_infinite() {
        if d > 0.0 { "Infinity".to_string() } else { "-Infinity".to_string() }
    } else if d == d.trunc() && d.abs() < 1e7 {
        format!("{d:.1}")
    } else {
        format!("{d}")
    }
}

/// `Object.toString()` of a value.
pub fn to_s(v: &Val) -> String {
    match v {
        Val::Null => "null".into(),
        Val::Bool(b) => b.to_string(),
        Val::Int(i) => i.to_string(),
        Val::Dbl(d) => java_double_string(*d),
        Val::Str(s) => s.clone(),
        Val::List(l) => format!("[{}]", l.iter().map(to_s).collect::<Vec<_>>().join(", ")),
        Val::Vc => "[VC]".into(),
        Val::Genotype(_) => "[Genotype]".into(),
    }
}

fn nfe(s: &str) -> Fail {
    Fail::Crash(format!("java.lang.NumberFormatException: For input string: \"{s}\""))
}

/// `JexlArithmetic.toDouble`
fn to_double(v: &Val) -> Result<f64, Fail> {
    match v {
        Val::Null => Err(Fail::Jexl("jexl.null".into())),
        Val::Int(i) => Ok(*i as f64),
        Val::Dbl(d) => Ok(*d),
        Val::Bool(b) => Ok(if *b { 1.0 } else { 0.0 }),
        Val::Str(s) => {
            let t = s.trim();
            if t.is_empty() {
                Ok(0.0)
            } else {
                m2_filter::vcf::parse_java_double(t).filter(|_| !t.eq_ignore_ascii_case("nan") || t == "NaN").ok_or_else(|| nfe(t))
            }
        }
        other => Err(Fail::Jexl(format!("Double coercion: {}", to_s(other)))),
    }
}

/// `JexlArithmetic.toLong`
fn to_long(v: &Val) -> Result<i64, Fail> {
    match v {
        Val::Null => Err(Fail::Jexl("jexl.null".into())),
        Val::Int(i) => Ok(*i),
        Val::Dbl(d) => Ok(if d.is_nan() { 0 } else { *d as i64 }),
        Val::Bool(b) => Ok(*b as i64),
        Val::Str(s) => {
            if s.is_empty() {
                Ok(0)
            } else {
                s.parse::<i64>().map_err(|_| nfe(s))
            }
        }
        other => Err(Fail::Jexl(format!("Long coercion: {}", to_s(other)))),
    }
}

/// `JexlArithmetic.toBoolean`
fn to_boolean(v: &Val) -> Result<bool, Fail> {
    match v {
        Val::Null => Err(Fail::Jexl("jexl.null".into())),
        Val::Bool(b) => Ok(*b),
        Val::Int(i) => Ok(*i != 0),
        Val::Dbl(d) => Ok(!d.is_nan() && *d != 0.0),
        Val::Str(s) => Ok(s.eq_ignore_ascii_case("true")),
        other => Err(Fail::Jexl(format!("Boolean coercion: {}", to_s(other)))),
    }
}

fn same_class(l: &Val, r: &Val) -> bool {
    std::mem::discriminant(l) == std::mem::discriminant(r)
}

/// `JexlArithmetic.equals`
fn equals(l: &Val, r: &Val) -> Result<bool, Fail> {
    Ok(match (l, r) {
        (Val::Null, Val::Null) => true,
        (Val::Null, _) | (_, Val::Null) => false,
        _ if same_class(l, r) => l == r,
        _ if matches!(l, Val::Dbl(_)) || matches!(r, Val::Dbl(_)) => to_double(l)? == to_double(r)?,
        _ if matches!(l, Val::Int(_)) || matches!(r, Val::Int(_)) => to_long(l)? == to_long(r)?,
        _ if matches!(l, Val::Bool(_)) || matches!(r, Val::Bool(_)) => to_boolean(l)? == to_boolean(r)?,
        _ if matches!(l, Val::Str(_)) || matches!(r, Val::Str(_)) => to_s(l) == to_s(r),
        _ => false,
    })
}

/// `JexlArithmetic.compare`
fn compare(l: &Val, r: &Val, op: &str) -> Result<std::cmp::Ordering, Fail> {
    use std::cmp::Ordering::*;
    if matches!(l, Val::Dbl(_)) || matches!(r, Val::Dbl(_)) {
        let (a, b) = (to_double(l)?, to_double(r)?);
        return Ok(if a.is_nan() {
            if b.is_nan() { Equal } else { Less }
        } else if b.is_nan() {
            Greater
        } else if a < b {
            Less
        } else if a > b {
            Greater
        } else {
            Equal
        });
    }
    if matches!(l, Val::Int(_)) || matches!(r, Val::Int(_)) {
        return Ok(to_long(l)?.cmp(&to_long(r)?));
    }
    if matches!(l, Val::Str(_)) || matches!(r, Val::Str(_)) {
        return Ok(crate::vcfrt::java_cmp(&to_s(l), &to_s(r)));
    }
    if let (Val::Bool(a), Val::Bool(b)) = (l, r) {
        return Ok(a.cmp(b));
    }
    Err(Fail::Jexl(format!("Object comparison:({} {op} {})", to_s(l), to_s(r))))
}

/// `JexlArithmetic.isFloatingPointNumber`: a Float / Double, or a string that looks like one
fn floating_number(v: &Val) -> bool {
    match v {
        Val::Dbl(_) => true,
        Val::Str(s) => s.contains('.') || s.contains('e') || s.contains('E'),
        _ => false,
    }
}

/// The integer of `JexlArithmetic.toBigInteger`.
fn to_big(v: &Val) -> Result<i128, Fail> {
    match v {
        Val::Null => Err(Fail::Jexl("jexl.null".into())),
        Val::Int(i) => Ok(*i as i128),
        Val::Dbl(d) => Ok(if d.is_nan() { 0 } else { *d as i128 }),
        Val::Bool(b) => Ok(*b as i128),
        Val::Str(s) => {
            if s.is_empty() {
                Ok(0)
            } else {
                s.parse::<i128>().map_err(|_| nfe(s))
            }
        }
        other => Err(Fail::Jexl(format!("BigInteger coercion: {}", to_s(other)))),
    }
}

fn arith(op: char, l: &Val, r: &Val) -> Result<Val, Fail> {
    if matches!(l, Val::Null) && matches!(r, Val::Null) {
        return Err(Fail::Jexl("jexl.null".into()));
    }
    if floating_number(l) || floating_number(r) {
        let (a, b) = match (to_double(l), to_double(r)) {
            (Ok(a), Ok(b)) => (a, b),
            // `+` falls back to string concatenation when a side is not a number
            (Err(Fail::Crash(_)), _) | (_, Err(Fail::Crash(_))) if op == '+' => return Ok(Val::Str(format!("{}{}", to_s(l), to_s(r)))),
            (Err(e), _) | (_, Err(e)) => return Err(e),
        };
        return Ok(Val::Dbl(match op {
            '+' => a + b,
            '-' => a - b,
            '*' => a * b,
            '/' => {
                if b == 0.0 {
                    return Err(Fail::Jexl("/".into()));
                }
                a / b
            }
            _ => {
                if b == 0.0 {
                    return Err(Fail::Jexl("%".into()));
                }
                a % b
            }
        }));
    }
    let (a, b) = match (to_big(l), to_big(r)) {
        (Ok(a), Ok(b)) => (a, b),
        (Err(Fail::Crash(_)), _) | (_, Err(Fail::Crash(_))) if op == '+' => return Ok(Val::Str(format!("{}{}", to_s(l), to_s(r)))),
        (Err(e), _) | (_, Err(e)) => return Err(e),
    };
    let v = match op {
        '+' => a + b,
        '-' => a - b,
        '*' => a * b,
        '/' => {
            if b == 0 {
                return Err(Fail::Jexl("/".into()));
            }
            a / b
        }
        _ => {
            if b == 0 {
                return Err(Fail::Jexl("%".into()));
            }
            // BigInteger.mod: never negative
            a.rem_euclid(b.abs())
        }
    };
    Ok(Val::Int(v as i64))
}

impl Ctx<'_> {
    fn info_value(&self, key: &str) -> Option<Val> {
        let (_, v) = self.site.info.iter().find(|(k, _)| k == key)?;
        Some(match v {
            None => Val::Bool(true),
            Some(s) if s.contains(',') => Val::List(s.split(',').map(|x| Val::Str(x.to_string())).collect()),
            Some(s) => Val::Str(s.clone()),
        })
    }

    fn geno(&self, i: usize) -> Result<&Geno, Fail> {
        self.touched.set(true);
        self.genotypes.get(i).ok_or_else(|| Fail::Crash("the record has no such genotype".into()))
    }

    fn count(&self, name: &str) -> i64 {
        self.touched.set(true);
        self.genotypes.iter().filter(|g| genotype_type_name(g) == name).count() as i64
    }

    fn flag(b: bool) -> Val {
        Val::Str(if b { "1" } else { "0" }.to_string())
    }

    /// `VariantJEXLContext.get` / `GenotypeJEXLContext.get`; `None`: the variable is undefined.
    fn variable(&self, name: &str) -> Result<Option<Val>, Fail> {
        if let Some(gi) = self.g {
            let g = self.geno(gi)?;
            let v = match name {
                "g" => Some(Val::Genotype(gi)),
                "GT" => Some(Val::Str(self.genotype_string(g))),
                "isHom" => Some(Self::flag(g.is_hom())),
                "isHomRef" => Some(Self::flag(g.is_hom_ref())),
                "isHet" => Some(Self::flag(g.is_het())),
                "isHomVar" => Some(Self::flag(g.is_hom_var())),
                "isCalled" => Some(Self::flag(g.is_called())),
                "isNoCall" => Some(Self::flag(g.is_no_call())),
                "isMixed" => Some(Self::flag(g.is_mixed())),
                "isAvailable" => Some(Self::flag(!g.alleles.is_empty())),
                "isPassFT" => Some(Self::flag(g.filters.is_none())),
                "FT" => Some(Val::Str(g.filters.clone().unwrap_or_else(|| "PASS".to_string()))),
                "GQ" => Some(Val::Int(g.gq.unwrap_or(-1) as i64)),
                _ => None,
            };
            if v.is_some() {
                return Ok(v);
            }
            if let Some(v) = Self::any_attribute(g, name, false) {
                return Ok(Some(v));
            }
            if g.filters.as_ref().is_some_and(|f| f.contains(name)) {
                return Ok(Some(Self::flag(true)));
            }
        }
        let s = self.site;
        Ok(match name {
            "vc" => Some(Val::Vc),
            "CHROM" => Some(Val::Str(s.contig.clone())),
            "POS" => Some(Val::Int(s.pos)),
            "TYPE" => Some(Val::Str(variant_type_name(&s.alleles).to_string())),
            // -10 * log10PError; a missing QUAL has log10PError 1.0
            "QUAL" => Some(Val::Dbl(-10.0 * s.qual.unwrap_or(1.0))),
            "N_ALLELES" => Some(Val::Int(s.alleles.len() as i64)),
            "FILTER" => Some(Self::flag(s.is_filtered())),
            "homRefCount" => Some(Val::Int(self.count("HOM_REF"))),
            "hetCount" => Some(Val::Int(self.count("HET"))),
            "homVarCount" => Some(Val::Int(self.count("HOM_VAR"))),
            _ => match self.info_value(name) {
                Some(v) => Some(v),
                None => s.filters.as_ref().is_some_and(|f| f.iter().any(|x| x == name)).then(|| Self::flag(true)),
            },
        })
    }

    fn genotype_string(&self, g: &Geno) -> String {
        if g.alleles.is_empty() {
            return "NA".to_string();
        }
        let sep = if g.phased { "|" } else { "/" };
        g.alleles.iter().map(|a| a.map_or(".".to_string(), |i| self.site.alleles[i].clone())).collect::<Vec<_>>().join(sep)
    }

    /// `Genotype.getAnyAttribute` (`only_if_present`: `hasAnyAttribute` decides, as in `GenotypeJEXLContext`)
    fn any_attribute(g: &Geno, key: &str, always: bool) -> Option<Val> {
        let ints = |v: &Option<Vec<i32>>| Val::List(v.as_ref().map(|v| v.iter().map(|x| Val::Int(*x as i64)).collect()).unwrap_or_default());
        match key {
            "GT" => (always || !g.alleles.is_empty()).then(|| Val::List(Vec::new())),
            "GQ" => (always || g.gq.is_some()).then(|| Val::Int(g.gq.unwrap_or(-1) as i64)),
            "AD" => (always || g.ad.is_some()).then(|| ints(&g.ad)),
            "PL" => (always || g.pl.is_some()).then(|| ints(&g.pl)),
            "DP" => (always || g.dp.is_some()).then(|| Val::Int(g.dp.unwrap_or(-1) as i64)),
            "FT" => Some(g.filters.clone().map_or(Val::Null, Val::Str)),
            k => match g.attr(k) {
                Some(v) => Some(Val::Str(v.to_string())),
                None => always.then_some(Val::Null),
            },
        }
    }

    fn str_arg(args: &[Val], method: &str) -> Result<String, Fail> {
        match args.first() {
            Some(Val::Str(s)) => Ok(s.clone()),
            _ => Err(Fail::Crash(format!("{method}() needs a string argument"))),
        }
    }

    fn call(&self, recv: &Val, name: &str, args: &[Val]) -> Result<Val, Fail> {
        let s = self.site;
        match recv {
            Val::Vc => {
                let t = variant_type_name(&s.alleles);
                Ok(match name {
                    "isSNP" => Val::Bool(t == "SNP"),
                    "isIndel" => Val::Bool(t == "INDEL"),
                    "isMNP" => Val::Bool(t == "MNP"),
                    "isSymbolic" => Val::Bool(t == "SYMBOLIC"),
                    "isMixed" => Val::Bool(t == "MIXED"),
                    "isBiallelic" => Val::Bool(s.alleles.len() == 2),
                    "isVariant" => Val::Bool(t != "NO_VARIATION"),
                    "isFiltered" => Val::Bool(s.is_filtered()),
                    "isNotFiltered" => Val::Bool(!s.is_filtered()),
                    "isSimpleIndel" => Val::Bool(is_simple_indel(&s.alleles)),
                    "isSimpleInsertion" => Val::Bool(is_simple_indel(&s.alleles) && s.alleles[0].len() == 1),
                    "isSimpleDeletion" => Val::Bool(is_simple_indel(&s.alleles) && s.alleles[1].len() == 1),
                    "isComplexIndel" => Val::Bool(t == "INDEL" && !is_simple_indel(&s.alleles)),
                    "getStart" => Val::Int(s.pos),
                    "getEnd" => Val::Int(s.end()),
                    "getContig" | "getChr" => Val::Str(s.contig.clone()),
                    "getID" => Val::Str(s.id.clone()),
                    "hasID" => Val::Bool(s.id != "."),
                    "getNAlleles" => Val::Int(s.alleles.len() as i64),
                    "getNSamples" => Val::Int(self.samples.len() as i64),
                    "getType" => Val::Str(t.to_string()),
                    "getPhredScaledQual" => Val::Dbl(s.qual.unwrap_or(1.0) * -10.0 + 0.0),
                    "hasLog10PError" => Val::Bool(s.qual.is_some()),
                    "hasGenotypes" => Val::Bool(!self.samples.is_empty()),
                    "getAttribute" => self.info_value(&Self::str_arg(args, name)?).unwrap_or(Val::Null),
                    "hasAttribute" => Val::Bool(s.has_attr(&Self::str_arg(args, name)?)),
                    // an exception inside a method (NumberFormatException of a value that is not a number,
                    // ClassCastException of a list) is a JexlException: the expression has no value
                    "getAttributeAsInt" => match self.info_value(&Self::str_arg(args, name)?) {
                        None => args.get(1).cloned().unwrap_or(Val::Null),
                        Some(Val::Str(v)) => Val::Int(v.parse::<i32>().map_err(|_| Fail::Jexl("method invocation error".into()))? as i64),
                        Some(_) => return Err(Fail::Jexl("method invocation error".into())),
                    },
                    "getAttributeAsDouble" => match self.info_value(&Self::str_arg(args, name)?) {
                        None => args.get(1).cloned().unwrap_or(Val::Null),
                        Some(Val::Str(v)) => Val::Dbl(m2_filter::vcf::parse_java_double(&v).ok_or_else(|| Fail::Jexl("method invocation error".into()))?),
                        Some(_) => return Err(Fail::Jexl("method invocation error".into())),
                    },
                    "getAttributeAsString" => match self.info_value(&Self::str_arg(args, name)?) {
                        None => args.get(1).cloned().unwrap_or(Val::Null),
                        Some(v) => Val::Str(to_s(&v)),
                    },
                    "getGenotype" => match args.first() {
                        Some(Val::Str(sample)) => match self.samples.iter().position(|x| x == sample) {
                            Some(i) => Val::Genotype(i),
                            None => Val::Null,
                        },
                        Some(Val::Int(i)) if (*i as usize) < self.samples.len() => Val::Genotype(*i as usize),
                        _ => return Err(Fail::Crash("getGenotype() needs a sample name or index".into())),
                    },
                    "getHomRefCount" => Val::Int(self.count("HOM_REF")),
                    "getHetCount" => Val::Int(self.count("HET")),
                    "getHomVarCount" => Val::Int(self.count("HOM_VAR")),
                    "getNoCallCount" => Val::Int(self.count("NO_CALL")),
                    "getCalledChrCount" => {
                        self.touched.set(true);
                        Val::Int(self.genotypes.iter().filter(|g| g.filters.is_none()).map(|g| g.alleles.iter().filter(|a| a.is_some()).count() as i64).sum())
                    }
                    "isPolymorphicInSamples" => {
                        // !isMonomorphicInSamples: a variant whose called alleles are not all the reference
                        let variant = s.alleles.len() > 1;
                        if variant && !self.samples.is_empty() {
                            self.touched.set(true);
                        }
                        Val::Bool(variant && (self.samples.is_empty() || self.genotypes.iter().any(|g| g.filters.is_none() && g.alleles.iter().any(|a| a.is_some_and(|i| i > 0)))))
                    }
                    _ => return Err(Fail::Jexl(format!("unknown, ambiguous or inaccessible method {name}"))),
                })
            }
            Val::Genotype(gi) => {
                let g = self.geno(*gi)?;
                let ints = |v: &Option<Vec<i32>>| v.as_ref().map_or(Val::Null, |v| Val::List(v.iter().map(|x| Val::Int(*x as i64)).collect()));
                Ok(match name {
                    "getDP" => Val::Int(g.dp.unwrap_or(-1) as i64),
                    "getGQ" => Val::Int(g.gq.unwrap_or(-1) as i64),
                    "getAD" => ints(&g.ad),
                    "getPL" => ints(&g.pl),
                    "hasDP" => Val::Bool(g.dp.is_some()),
                    "hasGQ" => Val::Bool(g.gq.is_some()),
                    "hasAD" => Val::Bool(g.ad.is_some()),
                    "hasPL" => Val::Bool(g.pl.is_some()),
                    "isHet" => Val::Bool(g.is_het()),
                    "isHom" => Val::Bool(g.is_hom()),
                    "isHomRef" => Val::Bool(g.is_hom_ref()),
                    "isHomVar" => Val::Bool(g.is_hom_var()),
                    "isCalled" => Val::Bool(g.is_called()),
                    "isNoCall" => Val::Bool(g.is_no_call()),
                    "isMixed" => Val::Bool(g.is_mixed()),
                    "isAvailable" => Val::Bool(!g.alleles.is_empty()),
                    "isFiltered" => Val::Bool(g.filters.is_some()),
                    "isPhased" => Val::Bool(g.phased),
                    "getPloidy" => Val::Int(g.alleles.len() as i64),
                    "getType" => Val::Str(genotype_type_name(g).to_string()),
                    "getFilters" => g.filters.clone().map_or(Val::Null, Val::Str),
                    "getSampleName" => Val::Str(self.samples[*gi].clone()),
                    "getGenotypeString" => Val::Str(self.genotype_string(g)),
                    "getAnyAttribute" => Self::any_attribute(g, &Self::str_arg(args, name)?, true).unwrap_or(Val::Null),
                    "getExtendedAttribute" => g.attr(&Self::str_arg(args, name)?).map_or(Val::Null, |v| Val::Str(v.to_string())),
                    "hasAnyAttribute" => Val::Bool(Self::any_attribute(g, &Self::str_arg(args, name)?, false).is_some()),
                    "hasExtendedAttribute" => Val::Bool(g.attr(&Self::str_arg(args, name)?).is_some()),
                    _ => return Err(Fail::Jexl(format!("unknown, ambiguous or inaccessible method {name}"))),
                })
            }
            Val::List(l) => Ok(match name {
                "size" => Val::Int(l.len() as i64),
                "contains" => Val::Bool(args.first().is_some_and(|a| l.contains(a))),
                "get" => match args.first() {
                    Some(Val::Int(i)) if (*i as usize) < l.len() => l[*i as usize].clone(),
                    _ => return Err(Fail::Crash("java.lang.IndexOutOfBoundsException".into())),
                },
                _ => return Err(Fail::Jexl(format!("unknown, ambiguous or inaccessible method {name}"))),
            }),
            // a method call on null: JEXL reports it as an unknown method
            _ => Err(Fail::Jexl(format!("unknown, ambiguous or inaccessible method {name}"))),
        }
    }

    pub fn eval(&self, e: &Expr) -> Result<Val, Fail> {
        Ok(match e {
            Expr::Lit(v) => v.clone(),
            Expr::Var(name) => match self.variable(name)? {
                Some(v) => v,
                None => return Err(Fail::UndefinedVariable(name.clone())),
            },
            Expr::Not(x) => Val::Bool(!to_boolean(&self.eval(x)?)?),
            Expr::Neg(x) => match self.eval(x)? {
                Val::Int(i) => Val::Int(-i),
                Val::Dbl(d) => Val::Dbl(-d),
                other => return Err(Fail::Jexl(format!("Object negation:({})", to_s(&other)))),
            },
            Expr::And(a, b) => {
                if !to_boolean(&self.eval(a)?)? {
                    Val::Bool(false)
                } else {
                    Val::Bool(to_boolean(&self.eval(b)?)?)
                }
            }
            Expr::Or(a, b) => {
                if to_boolean(&self.eval(a)?)? {
                    Val::Bool(true)
                } else {
                    Val::Bool(to_boolean(&self.eval(b)?)?)
                }
            }
            Expr::Cmp(op, a, b) => {
                let (l, r) = (self.eval(a)?, self.eval(b)?);
                use std::cmp::Ordering::*;
                let null = matches!(l, Val::Null) || matches!(r, Val::Null);
                Val::Bool(match *op {
                    "==" => equals(&l, &r)?,
                    "!=" => !equals(&l, &r)?,
                    "<" => !null && compare(&l, &r, "<")? == Less,
                    ">" => !null && compare(&l, &r, ">")? == Greater,
                    "<=" => !null && compare(&l, &r, "<=")? != Greater,
                    _ => !null && compare(&l, &r, ">=")? != Less,
                })
            }
            Expr::Arith(op, a, b) => arith(*op, &self.eval(a)?, &self.eval(b)?)?,
            Expr::Call(recv, name, args) => {
                let r = self.eval(recv)?;
                let mut vals = Vec::with_capacity(args.len());
                for a in args {
                    vals.push(self.eval(a)?);
                }
                self.call(&r, name, &vals)?
            }
            Expr::Index(a, i) => {
                let (l, idx) = (self.eval(a)?, self.eval(i)?);
                match (&l, &idx) {
                    (Val::List(v), Val::Int(i)) => match v.get(*i as usize) {
                        Some(x) => x.clone(),
                        None => return Err(Fail::Jexl(format!("array index {i} out of bounds"))),
                    },
                    // JEXL: a property that cannot be resolved is null
                    _ => Val::Null,
                }
            }
        })
    }

    /// The match of htsjdk's `JEXLMap`: `Ok(None)` = the missing-value treatment decides. `silent`: the JEXL engine
    /// swallows its own exceptions (VariantFiltration sets this).
    pub fn matches(&self, e: &Expr, name: &str, silent: bool) -> Result<Option<bool>, String> {
        match self.eval(e) {
            Ok(Val::Bool(b)) => Ok(Some(b)),
            Ok(Val::Null) => Ok(None),
            Ok(other) => Err(format!("java.lang.ClassCastException: the JEXL expression {name} evaluates to {} instead of a Boolean", to_s(&other))),
            Err(Fail::UndefinedVariable(_)) => Ok(None),
            Err(Fail::Jexl(m)) => {
                if silent {
                    Ok(None)
                } else {
                    Err(format!("java.lang.IllegalArgumentException: Invalid JEXL expression detected for {name} ({m})"))
                }
            }
            Err(Fail::Crash(m)) => Err(m),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vcfrt::Genos;

    fn site() -> Site {
        Site {
            contig: "20".into(),
            pos: 100,
            id: ".".into(),
            alleles: vec!["A".into(), "G".into()],
            qual: None,
            filters: Some(vec!["weak_evidence".into()]),
            info: vec![("DP".into(), Some("445".into())), ("TLOD".into(), Some("13.71".into())), ("MBQ".into(), Some("32,35".into())), ("POPAF".into(), Some("6.00".into())), ("DB".into(), None)],
            genotypes: Genos::None,
        }
    }

    fn m(expr: &str) -> Result<Option<bool>, String> {
        let s = site();
        let g = vec![Geno { alleles: vec![Some(0), Some(1)], dp: Some(246), ad: Some(vec![221, 25]), attrs: vec![("AF".into(), "0.059".into())], ..Default::default() }];
        let samples = vec!["tumor".to_string()];
        Ctx { site: &s, samples: &samples, genotypes: &g, g: None, touched: Default::default() }.matches(&parse(expr)?, "f", true)
    }

    #[test]
    fn gatk_semantics() {
        // observed with GATK 4.6.1.0 VariantFiltration
        assert_eq!(m("TLOD > 13.71"), Ok(Some(false)));
        assert_eq!(m("TLOD >= 13.71"), Ok(Some(true)));
        assert_eq!(m("DP > 444"), Ok(Some(true)));
        assert_eq!(m("XYZ > 3 || DP > 0"), Ok(None));
        assert_eq!(m("DP > 0 || XYZ > 3"), Ok(Some(true)));
        assert_eq!(m("DP * 2 > 889"), Ok(Some(true)));
        assert_eq!(m("DP / 2 == 222"), Ok(Some(true)));
        assert_eq!(m("DP + 1 == 446"), Ok(Some(true)));
        assert_eq!(m("TLOD / 2 > 6.8"), Ok(Some(true)));
        assert_eq!(m("POPAF == \"6.00\""), Ok(Some(true)));
        assert!(m("POPAF == 6").unwrap_err().contains("NumberFormatException: For input string: \"6.00\""));
        assert_eq!(m("MBQ > 30"), Ok(None));
        assert_eq!(m("MBQ[1] == '35'"), Ok(Some(true)));
        assert_eq!(m("CHROM == 20 && TYPE == 'SNP' && QUAL < 0 && FILTER == 1 && weak_evidence == 1"), Ok(Some(true)));
        assert_eq!(m("vc.isSNP() && !vc.isIndel() && vc.hasAttribute('DB') && DB"), Ok(Some(true)));
        assert_eq!(m("vc.getGenotype('tumor').getAD().1 < 30 && vc.getGenotype(\"tumor\").getDP() > 200 && hetCount == 1"), Ok(Some(true)));
        assert!(m("DP").unwrap_err().contains("ClassCastException"));
        assert!(parse("DP =~ '4.*'").unwrap_err().contains("unsupported JEXL"));
        assert!(parse("vc.getAlleles().size() > 2").unwrap_err().contains("getAlleles"));
    }
}

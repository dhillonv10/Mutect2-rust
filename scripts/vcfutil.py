"""Minimal VCF helpers (no external deps)."""
import gzip

def opener(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)

def trim(pos, ref, alt):
    """Normalise an allele pair by trimming shared suffix then shared prefix."""
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt

class Rec:
    __slots__ = ("chrom", "pos", "ref", "alts", "filt", "info", "fmt", "samples", "line")
    def __init__(self, line, names):
        f = line.rstrip("\n").split("\t")
        self.line = line
        self.chrom, self.pos, self.ref = f[0], int(f[1]), f[3]
        self.alts = f[4].split(",")
        self.filt = f[6]
        self.info = {}
        for kv in f[7].split(";"):
            if kv == ".": continue
            k, _, v = kv.partition("=")
            self.info[k] = v
        self.fmt = f[8].split(":") if len(f) > 8 else []
        self.samples = {}
        for n, s in zip(names, f[9:]):
            self.samples[n] = dict(zip(self.fmt, s.split(":")))
    def key(self):
        return (self.chrom, self.pos, self.ref, ",".join(self.alts))
    def passed(self):
        return self.filt in (".", "PASS")

def read_vcf(path):
    names, recs, header = [], [], []
    with opener(path) as fh:
        for line in fh:
            if line.startswith("##"):
                header.append(line); continue
            if line.startswith("#"):
                names = line.rstrip("\n").split("\t")[9:]; continue
            recs.append(Rec(line, names))
    return header, names, recs

def read_masks(path):
    out = []
    if not path: return out
    for line in open(path):
        line = line.strip()
        if not line: continue
        c, _, r = line.partition(":")
        a, _, b = r.partition("-")
        out.append((c, int(a), int(b or a)))
    return out

def masked(masks, chrom, pos, end=None):
    end = end or pos
    return any(c == chrom and a <= end and pos <= b for c, a, b in masks)

#!/usr/bin/env python3
"""make_mito_sim.py CHRM.fasta SHIFTED.fasta BLACKLIST.bed OUT_PREFIX [COVERAGE] [SEED]

Simulated reads of one mitochondrial genome with planted variants, aligned twice, the way the mitochondria WDL sees
them: OUT_PREFIX.sam on chrM and OUT_PREFIX.shifted.sam on chrM shifted by 8000 bases (reads over the end of either
reference are soft-clipped there). Planted: SNVs, short insertions and deletions, sites with two alternate alleles,
at allele fractions from 0.01 to 1, in and outside the control region and on blacklisted sites.
OUT_PREFIX.truth.tsv lists them. Convert with Picard: SamFormatConverter, then BuildBamIndex."""
import sys, random
ref_path, shifted_path, blacklist, out = sys.argv[1:5]
coverage = int(sys.argv[5]) if len(sys.argv) > 5 else 400
rng = random.Random(int(sys.argv[6]) if len(sys.argv) > 6 else 7)
SHIFT, READ = 8000, 150

def fasta(p): return ''.join(l.strip() for l in open(p) if not l.startswith('>')).upper()
ref = fasta(ref_path); n = len(ref)
assert fasta(shifted_path) == ref[SHIFT:] + ref[:SHIFT], 'the second reference is not the first shifted by 8000'
black = [int(l.split('\t')[1]) for l in open(blacklist) if l.startswith('chrM')]

# variants by 0-based position: a list of (allele, fraction); an allele is ('S', base), ('I', bases) or ('D', length)
variants = {}
def other(b): return rng.choice([x for x in 'ACGT' if x != b])
sites = rng.sample(range(20, n - 20), 170) + [p for p in rng.sample(black, min(6, len(black)))] + [3, 10, n - 5, n - 12, 574, 575, 576, 16023, 16024, 16025]
for p in sites:
    if ref[p] == 'N' or any(abs(p - q) < 4 for q in variants): continue
    af = rng.choice([1.0, 1.0, 0.5, 0.3, 0.1, 0.05, 0.03, 0.02, 0.01])
    kind = rng.random()
    if kind < 0.70: variants[p] = [(('S', other(ref[p])), af)]
    elif kind < 0.80:
        a = other(ref[p]); b = rng.choice([x for x in 'ACGT' if x not in (a, ref[p])])
        variants[p] = [(('S', a), min(af, 0.5)), (('S', b), rng.choice([0.05, 0.2, 0.4]))]
    elif kind < 0.90: variants[p] = [(('I', ''.join(rng.choice('ACGT') for _ in range(rng.randint(1, 3)))), af)]
    else: variants[p] = [(('D', rng.randint(1, 3)), af)]
with open(out + '.truth.tsv', 'w') as t:
    t.write('pos\tref\tallele\tfraction\n')
    for p in sorted(variants):
        for (k, v), af in variants[p]: t.write(f'{p + 1}\t{ref[p]}\t{k}:{v}\t{af}\n')

def make_read(start):
    """One read from circular position start: bases and (op, length) over the circle."""
    seq, ops, p, used = [], [], start, 0
    def add(op, k=1):
        if ops and ops[-1][0] == op: ops[-1][1] += k
        else: ops.append([op, k])
    while used < READ:
        q = p % n
        allele = None
        if q in variants and 0 < used < READ - 4:
            r = rng.random()
            for a, af in variants[q]:
                if r < af: allele = a; break
                r -= af
        if allele is None: seq.append(ref[q]); add('M')
        elif allele[0] == 'S': seq.append(allele[1]); add('M')
        elif allele[0] == 'I': seq.append(ref[q]); add('M'); seq.extend(allele[1]); add('I', len(allele[1]))
        else: seq.append(ref[q]); add('M'); add('D', allele[1]); p += allele[1]
        p += 1; used += 1
    if ops[-1][0] != 'M':  # never end in an indel
        if ops[-1][0] == 'I': del seq[-ops[-1][1]:]
        ops.pop()
    seq = [b if rng.random() > 0.002 else other(b) for b in seq]
    return ''.join(seq), ops

def place(start, ops, length):
    """Alignment on a linear reference of the given length starting at circular offset `start`: (pos, cigar) with the
    part past the end soft-clipped (the smaller part is the clipped one)."""
    p, before, after = start, [], []   # ops before / after the end of the reference
    for op, k in ops:
        k = int(k)
        if op == 'I': (after if p >= length else before).append([op, k]); continue
        if p >= length: after.append([op, k])
        elif p + k <= length: before.append([op, k])
        else: before.append([op, length - p]); after.append([op, p + k - length])
        p += k
    read_len = lambda xs: sum(k for op, k in xs if op != 'D')
    trim = lambda xs: xs[:-1] if xs and xs[-1][0] != 'M' else xs
    if not after: return start + 1, ''.join(f'{k}{op}' for op, k in before)
    if read_len(before) >= read_len(after):
        before = trim(before); clip = sum(k for op, k in ops if op != 'D') - read_len(before)
        return start + 1, ''.join(f'{k}{op}' for op, k in before) + f'{clip}S'
    while after and after[0][0] != 'M': after.pop(0)
    clip = sum(int(k) for op, k in ops if op != 'D') - read_len(after)
    return 1, f'{clip}S' + ''.join(f'{k}{op}' for op, k in after)

COMP = str.maketrans('ACGT', 'TGCA')
reads = []
for i in range(coverage * n // READ):
    start = rng.randrange(n)
    seq, ops = make_read(start)
    qual = ''.join(chr(33 + rng.choice([30, 32, 34, 36, 37, 37, 38])) for _ in seq)
    reads.append((f'sim{i:06d}', 16 if rng.random() < 0.5 else 0, start, seq, ops, qual))

def write(path, shift, fasta_name):
    rows = []
    for name, flag, start, seq, ops, qual in reads:
        pos, cigar = place((start - shift) % n, ops, n)
        rows.append((pos, name, f'{name}\t{flag}\tchrM\t{pos}\t60\t{cigar}\t*\t0\t0\t{seq}\t{qual}\tRG:Z:sim'))
    rows.sort(key=lambda r: (r[0], r[1]))
    with open(path, 'w') as f:
        f.write(f'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrM\tLN:{n}\n@RG\tID:sim\tSM:mitosim\tPL:ILLUMINA\tLB:sim\tPU:sim\n')
        for r in rows: f.write(r[2] + '\n')
write(out + '.sam', 0, ref_path)
write(out + '.shifted.sam', SHIFT, shifted_path)
print(f'{len(reads)} reads, {sum(len(v) for v in variants.values())} planted alleles at {len(variants)} sites')

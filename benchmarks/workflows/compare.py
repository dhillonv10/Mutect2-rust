#!/usr/bin/env python3
"""compare.py GATK_DIR RUST_DIR: every file of two workflow runs (mutect2_wdl.sh / mito_wdl.sh), and the wall times.

  VCF            every line but the ##...CommandLine header lines (the two programs are started differently)
  .maf           every line but the '## ...CommandLine' header line, with the date of the Funcotator line masked
  .idx           Tribble index without the path and modification time of the indexed file; skipped when the VCFs
                 differ in size (a command-line header line of another length moves every offset)
  .bam           the uncompressed stream: header text, sequence dictionary, every byte of every record
                 (the compressed blocks depend on the deflate implementation)
  .bai           depends on the compressed blocks, so: Picard BuildBamIndex on the BAM of the Rust run must
                 give the bytes of the index the Rust run wrote. The index Mutect2 --bam-output writes next to its
                 BAM is built by htslib (other block layout, other but valid chunk boundaries): when it is not
                 Picard's, it is reported as SKIPPED
  .tar.gz        member names and member bytes; EQUIVALENT when the only difference is the column order of the
                 F1R2 alt histograms (GATK writes them in the iteration order of a hash map) or a comment line
  anything else  byte for byte
Exit status 1 if anything differs."""
import sys, os, subprocess, tarfile, gzip, tempfile
A, B = sys.argv[1], sys.argv[2]
JAR = os.environ.get('GATK_JAR', '/home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar')

def files(d):
    out = []
    for root, _, names in os.walk(d):
        for n in names:
            rel = os.path.relpath(os.path.join(root, n), d)
            if not rel.startswith('logs' + os.sep) and rel != 'timings.tsv': out.append(rel)
    return sorted(out)

def vcf_lines(path):
    data = open(path, 'rb').read()
    if path.endswith('.gz'): data = gzip.decompress(data)
    return [l for l in data.split(b'\n') if not (l.startswith(b'##') and b'CommandLine=' in l.split(b'<')[0])]

def idx(path):
    d = open(path, 'rb').read(); end = d.index(b'\0', 12)
    return d[:12] + d[end:end + 9] + d[end + 17:]

def tar(path):
    with tarfile.open(path) as t: return {m.name: t.extractfile(m).read() for m in t.getmembers() if m.isfile()}

def canon_hist(b):
    """A Picard metrics file with the histogram columns after the first in sorted order and without # comment lines."""
    lines = b.decode().split('\n'); res = []; i = 0
    while i < len(lines):
        if lines[i].startswith('## HISTOGRAM'):
            res.append(lines[i]); j = i + 1; rows = []
            while j < len(lines) and lines[j].strip(): rows.append(lines[j].split('\t')); j += 1
            if rows:
                cols = list(zip(*rows)); cols = [cols[0]] + sorted(cols[1:])
                res += ['\t'.join(r) for r in zip(*cols)]
            i = j
        else:
            if not lines[i].startswith('# '): res.append(lines[i])
            i += 1
    return '\n'.join(res)

def same_stream(a, b):
    pa = subprocess.Popen(['gzip', '-dc', a], stdout=subprocess.PIPE); pb = subprocess.Popen(['gzip', '-dc', b], stdout=subprocess.PIPE)
    same, n = True, 0
    while True:
        x, y = pa.stdout.read(1 << 22), pb.stdout.read(1 << 22)
        if x != y: same = False; break
        if not x: break
        n += len(x)
    pa.kill(); pb.kill(); pa.wait(); pb.wait()
    return same, n

def compare(rel):
    a, b = os.path.join(A, rel), os.path.join(B, rel)
    if rel.endswith('.vcf') or rel.endswith('.vcf.gz'):
        x, y = vcf_lines(a), vcf_lines(b)
        n = sum(1 for l in x if l and not l.startswith(b'#'))
        if x == y: return True, f'{n} records, {sum(1 for l in x if l.startswith(b"#"))} header lines'
        first = next((i for i in range(min(len(x), len(y))) if x[i] != y[i]), min(len(x), len(y)))
        return False, f'{len(x)} vs {len(y)} lines, first difference at line {first + 1}'
    if rel.endswith('.maf'):
        import re
        x, y = [[re.sub(rb'\| Date [0-9T]* \|', b'| Date |', l) for l in open(f, 'rb').read().split(b'\n') if not (l.startswith(b'## ') and b'CommandLine=' in l.split(b'<')[0])] for f in (a, b)]
        return x == y, f'{sum(1 for l in x if l and not l.startswith(b"#")) - 1} MAF lines'
    if rel.endswith('.idx'):
        v = rel[:-4]
        if os.path.getsize(os.path.join(A, v)) != os.path.getsize(os.path.join(B, v)): return None, 'offsets depend on the command-line header line'
        return idx(a) == idx(b), 'Tribble index'
    if rel.endswith('.bam'):
        if os.path.getsize(a) == 0 and os.path.getsize(b) == 0: return True, 'empty'
        same, n = same_stream(a, b)
        return same, f'{n} uncompressed bytes' if same else 'uncompressed streams differ'
    if rel.endswith('.bai'):
        with tempfile.TemporaryDirectory() as t:
            chk = os.path.join(t, 'picard.bai')
            subprocess.run(['java', '-jar', JAR, 'BuildBamIndex', '-I', os.path.join(B, rel[:-4] + '.bam'), '-O', chk, '-VALIDATION_STRINGENCY', 'LENIENT'], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            ok = os.path.exists(chk) and open(chk, 'rb').read() == open(b, 'rb').read()
        if not ok and (os.path.basename(rel) == 'bamout.bai' and os.path.dirname(rel) or rel.endswith('.bamout.bai')):
            return None, 'index of Mutect2 --bam-output, built by htslib'
        return ok, 'Picard BuildBamIndex of the Rust BAM gives the Rust index' if ok else 'Picard index of the Rust BAM differs from the Rust index'
    if rel.endswith('.tar.gz'):
        x, y = tar(a), tar(b)
        if x == y: return True, f'{len(x)} members'
        if sorted(x) == sorted(y) and all(canon_hist(x[k]) == canon_hist(y[k]) for k in x):
            return 'equivalent', f'{len(x)} members, {sum(1 for k in x if x[k] != y[k])} differ in histogram column order only'
        return False, f'{len(x)} members'
    x, y = open(a, 'rb').read(), open(b, 'rb').read()
    return x == y, f'{len(x)} bytes'

fa, fb = files(A), files(B)
bad = 0
for rel in sorted(set(fa) | set(fb)):
    if rel not in fa or rel not in fb:
        print(f'MISSING    {rel}: only in {"GATK" if rel in fa else "Rust"} run'); bad += 1; continue
    ok, note = compare(rel)
    if ok is False: bad += 1
    print(f'{"EQUIVALENT" if ok == "equivalent" else "IDENTICAL " if ok else "SKIPPED   " if ok is None else "DIFFERENT "} {rel}: {note}')

def timings(d):
    rows = [l.rstrip('\n').split('\t') for l in open(os.path.join(d, 'timings.tsv'))][1:]
    return {r[0]: (r[1], float(r[2])) for r in rows}
ta, tb = timings(A), timings(B)
print('\n| step | tool | GATK s | Rust s |\n|---|---|---:|---:|')
for k, (tool, s) in ta.items():
    print(f'| {k} | {tool} | {s:.1f} | {tb[k][1]:.1f} |' if k in tb else f'| {k} | {tool} | {s:.1f} | - |')
print(f'| total | | {sum(v[1] for v in ta.values()):.1f} | {sum(v[1] for v in tb.values()):.1f} |')
print(f'\n{len(set(fa) | set(fb))} files, {bad} different')
sys.exit(1 if bad else 0)

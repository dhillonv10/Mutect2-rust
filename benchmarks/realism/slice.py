#!/usr/bin/env python3 -I
"""slice.py URL OUT.bam [--ref FASTA] region... ; 'OTHER' = every non-primary contig with mapped reads; writes sorted indexed BAM"""
import pysam, sys, re
url, out = sys.argv[1], sys.argv[2]; regs = sys.argv[3:]; ref=None
if regs and regs[0]=="--ref": ref=regs[1]; regs=regs[2:]
idx = url + (".crai" if url.endswith(".cram") else ".bai") if "--idx" not in regs else None
kw = dict(reference_filename=ref) if ref else {}
try: a = pysam.AlignmentFile(url, **kw)
except Exception: a = pysam.AlignmentFile(url, index_filename=url[:-1]+"i", **kw)
names = list(a.references); prim = re.compile(r"^(chr)?([0-9]+|X|Y|M|MT)$")
exp = []
for r in regs:
    if r == "OTHER": exp += [s.contig for s in a.get_index_statistics() if s.mapped > 0 and not prim.match(s.contig)]
    else: exp.append(r)
def key(r):
    m = re.match(r"^(.*?)(?::([0-9,]+)-([0-9,]+))?$", r); return (names.index(m.group(1)), int((m.group(2) or "0").replace(",", "")))
exp.sort(key=key)
o = pysam.AlignmentFile(out, "wb", header=a.header); n = 0
for r in exp:
    m = re.match(r"^(.*?)(?::([0-9,]+)-([0-9,]+))?$", r)
    it = a.fetch(m.group(1), int(m.group(2).replace(",",""))-1, int(m.group(3).replace(",",""))) if m.group(2) else a.fetch(m.group(1))
    for x in it: o.write(x); n += 1
o.close(); pysam.index(out); print(out, n, "reads from", len(exp), "regions")

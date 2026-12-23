#!/usr/bin/env python3
"""Regenerates the fixtures in this directory (needs pysam and the DREAM set 4 BAMs + b37 chr20 reference).

    python3 make_fixtures.py /home/user/data

mini.fa is chr20:23440001-23452000 of human_g1k_v37 as contig "mini"; tumor.bam / normal.bam hold the read pairs of
DREAM tumor_4 / normal_4 that lie completely inside that window, shifted to the mini contig.
The expected/ files were produced by GATK 4.6.1.0 from these fixtures (commands in expected/README.txt).
"""
import os, sys, pysam
D = sys.argv[1] if len(sys.argv) > 1 else '/home/user/data'
OFF, LEN = 23440000, 12000
here = os.path.dirname(os.path.abspath(__file__))
os.chdir(here)

ref = pysam.FastaFile(f'{D}/human_g1k_v37.20.21.fasta').fetch('20', OFF, OFF + LEN)
with open('mini.fa', 'w') as f:
    f.write('>mini\n')
    for i in range(0, LEN, 60): f.write(ref[i:i + 60] + '\n')
pysam.faidx('mini.fa')
with open('mini.dict', 'w') as f:
    f.write('@HD\tVN:1.6\n@SQ\tSN:mini\tLN:%d\n' % LEN)
pysam.tabix_compress('mini.fa', 'mini.fa.gz', force=True)
pysam.faidx('mini.fa.gz')

def shifted(src, dst):
    b = pysam.AlignmentFile(f'{D}/{src}.bam')
    hd = b.header.to_dict()
    hd['SQ'] = [{'SN': 'mini', 'LN': LEN}]
    hd.pop('PG', None)
    out = pysam.AlignmentFile(dst, 'wb', header=pysam.AlignmentHeader.from_dict(hd))
    n = 0
    for r in b.fetch('20', OFF, OFF + LEN):
        if r.is_unmapped or r.mate_is_unmapped or r.next_reference_id != r.reference_id: continue
        if r.reference_start < OFF or r.reference_end > OFF + LEN: continue
        if r.next_reference_start < OFF or r.next_reference_start + 150 > OFF + LEN: continue
        a = pysam.AlignedSegment(out.header)
        a.query_name, a.flag, a.reference_id, a.reference_start = r.query_name, r.flag, 0, r.reference_start - OFF
        a.mapping_quality, a.cigartuples = r.mapping_quality, r.cigartuples
        a.next_reference_id, a.next_reference_start, a.template_length = 0, r.next_reference_start - OFF, r.template_length
        a.query_sequence, a.query_qualities = r.query_sequence, r.query_qualities
        a.set_tags([t for t in r.get_tags(with_value_type=True) if t[0] in ('RG', 'NM', 'MD')])
        out.write(a); n += 1
    out.close()
    return n

print('tumor reads', shifted('tumor_4', 'tumor.bam'), 'normal reads', shifted('normal_4', 'normal.bam'))
pysam.index('tumor.bam')                 # tumor.bam.bai
pysam.index('normal.bam', 'normal.bai')  # the other index naming GATK accepts
# CRAM 3.0 (readable by GATK 4.6.1.0 / htsjdk 4.1.3) and CRAM 3.1 (samtools default, different codecs)
pysam.view('-C', '--output-fmt-option', 'version=3.0', '-T', 'mini.fa', '-o', 'tumor.cram', 'tumor.bam', catch_stdout=False)
pysam.index('tumor.cram')
pysam.view('-C', '--output-fmt-option', 'version=3.1', '--output-fmt-option', 'use_lzma=1', '--output-fmt-option', 'use_bzip2=1', '-T', 'mini.fa', '-o', 'normal.v31.cram', 'normal.bam', catch_stdout=False)
pysam.index('normal.v31.cram', 'normal.v31.crai')

# --- inputs that must be rejected with a clear message -------------------------------------------------------
recs = [r for r in pysam.AlignmentFile('tumor.bam')][:200]
hdr = pysam.AlignmentFile('tumor.bam').header
# (1) records out of order under a valid index: uncompressed BGZF, two neighbours of equal size swapped, so the
#     index built for the sorted file fits byte for byte
def write(path, rs):
    o = pysam.AlignmentFile(path, 'wbu', header=hdr)
    for r in rs: o.write(r)
    o.close()
write('sorted_tmp.bam', recs)
pysam.index('sorted_tmp.bam')
size = lambda r: len(r.query_name) + len(r.cigartuples) * 4 + (r.query_length + 1) // 2 + r.query_length + sum(len(str(v)) for _, v in r.get_tags())
i = next(i for i in range(50, 199) if recs[i].reference_start < recs[i + 1].reference_start and size(recs[i]) == size(recs[i + 1])
         and [t[0] for t in recs[i].get_tags()] == [t[0] for t in recs[i + 1].get_tags()] and len(recs[i].get_tag('MD')) == len(recs[i + 1].get_tag('MD')))
sw = recs[:i] + [recs[i + 1], recs[i]] + recs[i + 2:]
write('unsorted.bam', sw)
assert os.path.getsize('unsorted.bam') == os.path.getsize('sorted_tmp.bam')
os.replace('sorted_tmp.bam.bai', 'unsorted.bam.bai'); os.remove('sorted_tmp.bam')
# (2) reads without RG tag (header keeps its @RG lines): GATK drops them (WellformedReadFilter)
o = pysam.AlignmentFile('some_reads_without_rg.bam', 'wb', header=hdr)
for k, r in enumerate(recs):
    if k % 3 == 0: r.set_tag('RG', None)
    o.write(r)
o.close(); pysam.index('some_reads_without_rg.bam')
# (3) no @RG lines at all
hd = hdr.to_dict(); hd.pop('RG', None)
o = pysam.AlignmentFile('no_rg.bam', 'wb', header=pysam.AlignmentHeader.from_dict(hd))
for r in pysam.AlignmentFile('tumor.bam'):
    a = pysam.AlignedSegment.fromstring(r.to_string(), o.header); a.set_tag('RG', None); o.write(a)
    if a.reference_start > 1500: break
o.close(); pysam.index('no_rg.bam')

# given alleles for the force-active hook: sites with and without reads, a filtered record, a deletion
with open('alleles.vcf', 'w') as f:
    f.write('##fileformat=VCFv4.2\n##FILTER=<ID=bad,Description="filtered record">\n##contig=<ID=mini,length=%d>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' % LEN)
    def rec(pos, n, alt, flt='.'):
        f.write('mini\t%d\t.\t%s\t%s\t.\t%s\t.\n' % (pos, ref[pos - 1:pos - 1 + n].upper(), alt, flt))
    b = lambda pos: 'A' if ref[pos - 1].upper() != 'A' else 'C'
    rec(40, 1, b(40))                 # near the contig start, no reads
    rec(3000, 1, b(3000))
    rec(3500, 1, b(3500), 'bad')      # filtered: ignored unless --force-call-filtered-alleles
    rec(5000, 6, ref[4999].upper())   # deletion: forces 5000..5005
    rec(6480, 1, b(6480), 'PASS')
    rec(9000, 1, b(9000))
    rec(11990, 1, b(11990))           # near the contig end

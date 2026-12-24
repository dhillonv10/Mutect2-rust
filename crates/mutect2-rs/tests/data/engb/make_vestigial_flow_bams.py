# convert.py <in.bam> <out prefix>: rewrites a flow BAM with `tp` tags into the two vestigial formats
#   <prefix>.ti.bam  no tp/t0; ti = 1 where tp > 0 (the alternative hmer is longer), else 0
#   <prefix>.kr.bam  no tp/t0; kr = the key in synthesis direction; kh/kf/kd = one sparse cell per base with tp != 0
#                    (hmer = run + tp, flow index, kd = base quality)
#   <prefix>.kr2.bam the same with other array types (kr B:s, kh B:C, kf B:i, kd B:C)
#   <prefix>.kr3.bam kr only (B:C)
#   <prefix>.krbad.bam as kr2 without kd for every 5th read (GATK: ArrayIndexOutOfBoundsException)
import array, sys, pysam
src = pysam.AlignmentFile(sys.argv[1]); pre = sys.argv[2]
fo = {rg['ID']: rg.get('FO', 'TGCA')[:4] for rg in src.header.to_dict()['RG']}
comp = str.maketrans('ACGTacgt', 'TGCAtgca')
def key_of(bases, order):
    key = []; loc = 0; f = 0
    while loc < len(bases):
        b = order[f % 4]; n = 0
        while loc < len(bases) and (bases[loc] == b or bases[loc] == 'N'): n += 1; loc += 1
        key.append(n); f += 1
    return key
outs = {k: pysam.AlignmentFile(f'{pre}.{k}.bam', 'wb', header=src.header) for k in ('ti', 'kr', 'kr2', 'kr3', 'krbad')}
n = 0
for r in src:
    tags = dict(r.get_tags())
    if 'tp' not in tags:
        for o in outs.values(): o.write(r)
        continue
    tp = list(tags['tp']); seq = r.query_sequence; quals = list(r.query_qualities)
    base = [x for x in r.get_tags(with_value_type=True) if x[0] not in ('tp', 't0')]
    # ti
    a = pysam.AlignedSegment.from_dict(r.to_dict(), src.header); a.set_tags(base); a.set_tag('ti', array.array('b', [1 if t > 0 else 0 for t in tp]))
    outs['ti'].write(a)
    # kr: everything in synthesis direction
    fwd, ftp, fq = (seq, tp, quals) if not r.is_reverse else (seq[::-1].translate(comp), tp[::-1], quals[::-1])
    key = key_of(fwd, fo[tags['RG']])
    kh, kf, kd = [], [], []
    b = 0
    for i, run in enumerate(key):
        for j in range(b, b + run):
            if ftp[j] != 0 and 0 <= run + ftp[j] <= 127:
                kh.append(run + ftp[j]); kf.append(i); kd.append(min(fq[j], 60))
        b += run
    for name, types in (('kr', ('b', 'b', 'H', 'b')), ('kr2', ('h', 'B', 'i', 'B')), ('krbad', ('h', 'B', 'i', 'B')), ('kr3', ('B',))):
        a = pysam.AlignedSegment.from_dict(r.to_dict(), src.header); a.set_tags(base)
        a.set_tag('kr', array.array(types[0], key))
        if name != 'kr3':
            a.set_tag('kh', array.array(types[1], kh)); a.set_tag('kf', array.array(types[2], kf))
            if not (name == 'krbad' and n % 5 == 0): a.set_tag('kd', array.array(types[3], kd))
        outs[name].write(a)
    n += 1
for k, o in outs.items(): o.close(); pysam.index(f'{pre}.{k}.bam')
print('converted', n, 'reads')

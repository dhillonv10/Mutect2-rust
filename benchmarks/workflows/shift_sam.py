#!/usr/bin/env python3
"""Rewrites a chrM SAM onto the reference shifted by 8000 bases: original position p becomes p-8000 (p > 8000) or
p+8569. Pairs with a read that spans the junction, or with mates on different sides of it, are dropped.
usage: shift_sam.py IN.sam OUT.sam SHIFTED.dict"""
import re, sys
src, dst, dict_path = sys.argv[1:4]
SHIFT, LEN = 8000, 16569
sq = [l.rstrip("\n") for l in open(dict_path) if l.startswith("@SQ")]
def side(pos, cigar):
    ref = sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar) if op in "MDN=X")
    end = pos + max(ref, 1) - 1
    if pos <= SHIFT < end:
        return None
    return 0 if end <= SHIFT else 1
def shifted(pos):
    return pos - SHIFT if pos > SHIFT else pos + (LEN - SHIFT)
reads = {}
lines = []
for line in open(src):
    if line.startswith("@"):
        lines.append(line)
        continue
    f = line.rstrip("\n").split("\t")
    s = side(int(f[3]), f[5]) if f[5] != "*" and f[2] != "*" else "u"
    reads.setdefault(f[0], set()).add(s)
    lines.append(f)
kept = dropped = 0
with open(dst, "w") as out:
    for item in lines:
        if isinstance(item, str):
            if item.startswith("@SQ"):
                if sq:
                    out.write("\n".join(sq) + "\n")
                    sq = None
            elif item.startswith("@HD"):
                out.write("@HD\tVN:1.6\tSO:unsorted\n")
            else:
                out.write(item)
            continue
        f = item
        sides = reads[f[0]]
        if None in sides or len(sides) != 1 or "u" in sides:
            dropped += 1
            continue
        f[3] = str(shifted(int(f[3])))
        if f[7] != "0":
            f[7] = str(shifted(int(f[7])))
        f = [x for x in f if not x.startswith(("OA:Z:", "SA:Z:", "XA:Z:"))]
        out.write("\t".join(f) + "\n")
        kept += 1
print(f"kept {kept} reads, dropped {dropped}", file=sys.stderr)

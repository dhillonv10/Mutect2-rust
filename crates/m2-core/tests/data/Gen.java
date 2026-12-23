import htsjdk.samtools.*;
import htsjdk.variant.variantcontext.Allele;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.Tail;
import org.broadinstitute.hellbender.utils.read.*;
import org.broadinstitute.hellbender.utils.clipping.ReadClipper;
import org.broadinstitute.hellbender.utils.haplotype.*;
import org.apache.commons.lang3.tuple.Pair;
import java.io.*;
import java.util.*;
import java.util.function.Supplier;

public class Gen {
    static Random rng = new Random(20241223L);
    static PrintStream out;
    static SAMFileHeader header;
    static final CigarOperator[] MID = {CigarOperator.M, CigarOperator.M, CigarOperator.M, CigarOperator.I, CigarOperator.D, CigarOperator.EQ, CigarOperator.X, CigarOperator.N};
    static final CigarOperator[] ALL = CigarOperator.values();

    static String cs(Cigar c) { if (c == null) return "NULLCIGAR"; if (c.isEmpty()) return "*"; StringBuilder sb = new StringBuilder(); for (CigarElement e : c.getCigarElements()) sb.append(e.getLength()).append((char) CigarOperator.enumToCharacter(e.getOperator())); return sb.toString(); }
    static int ri(int lo, int hi) { return lo + rng.nextInt(hi - lo + 1); }
    static boolean p(double x) { return rng.nextDouble() < x; }

    /** totally arbitrary element list (possibly invalid) */
    static Cigar wildCigar() {
        List<CigarElement> l = new ArrayList<>();
        int n = ri(1, 7);
        if (p(0.3)) l.add(new CigarElement(ri(1, 4), CigarOperator.H));
        if (p(0.4)) l.add(new CigarElement(ri(1, 4), CigarOperator.S));
        for (int i = 0; i < n; i++) {
            CigarOperator op = p(0.06) ? ALL[rng.nextInt(ALL.length)] : new CigarOperator[]{CigarOperator.M, CigarOperator.I, CigarOperator.D}[rng.nextInt(3)];
            l.add(new CigarElement(p(0.05) ? 0 : ri(1, 6), op));
        }
        if (p(0.4)) l.add(new CigarElement(ri(1, 4), CigarOperator.S));
        if (p(0.3)) l.add(new CigarElement(ri(1, 4), CigarOperator.H));
        return new Cigar(l);
    }
    /** structurally sane read cigar; may have indels at the ends / next to clips */
    static Cigar readCigar(boolean clips, boolean exotic) {
        List<CigarElement> l = new ArrayList<>();
        if (clips && p(0.15)) l.add(new CigarElement(ri(1, 5), CigarOperator.H));
        if (clips && p(0.35)) l.add(new CigarElement(ri(1, 6), CigarOperator.S));
        if (p(0.08)) l.add(new CigarElement(ri(1, 3), p(0.6) ? CigarOperator.I : CigarOperator.D));
        int blocks = ri(1, 4);
        for (int i = 0; i < blocks; i++) {
            CigarOperator m = exotic && p(0.1) ? (p(0.5) ? CigarOperator.EQ : CigarOperator.X) : CigarOperator.M;
            l.add(new CigarElement(ri(1, 9), m));
            if (i < blocks - 1) {
                double x = rng.nextDouble();
                if (x < 0.4) l.add(new CigarElement(ri(1, 4), CigarOperator.I));
                else if (x < 0.8) l.add(new CigarElement(ri(1, 4), CigarOperator.D));
                else if (x < 0.9) { l.add(new CigarElement(ri(1, 3), CigarOperator.D)); l.add(new CigarElement(ri(1, 3), CigarOperator.I)); }
                else if (x < 0.95) { l.add(new CigarElement(ri(1, 3), CigarOperator.I)); l.add(new CigarElement(ri(1, 3), CigarOperator.D)); }
                else if (exotic) l.add(new CigarElement(ri(1, 5), CigarOperator.N));
            }
        }
        if (p(0.08)) l.add(new CigarElement(ri(1, 3), p(0.6) ? CigarOperator.I : CigarOperator.D));
        if (clips && p(0.35)) l.add(new CigarElement(ri(1, 6), CigarOperator.S));
        if (clips && p(0.15)) l.add(new CigarElement(ri(1, 5), CigarOperator.H));
        return new Cigar(l);
    }
    static byte[] randBases(int n, String alphabet) { byte[] b = new byte[n]; for (int i = 0; i < n; i++) b[i] = (byte) alphabet.charAt(rng.nextInt(alphabet.length())); return b; }
    static String alpha() { double x = rng.nextDouble(); return x < 0.3 ? "A" : x < 0.6 ? "AC" : x < 0.8 ? "ACG" : "ACGT"; }
    static String q33(byte[] q) { if (q == null) return "~"; StringBuilder sb = new StringBuilder(); for (byte b : q) sb.append((char) (b + 33)); return sb.toString(); }
    static byte[] randQuals(int n) {
        byte[] q = new byte[n];
        for (int i = 0; i < n; i++) q[i] = (byte) ri(11, 40);
        int lo = p(0.5) ? ri(0, Math.min(n, 6)) : 0, hi = p(0.5) ? ri(0, Math.min(n, 6)) : 0;
        if (p(0.03)) lo = n;
        for (int i = 0; i < lo; i++) q[i] = (byte) ri(2, 10);
        for (int i = 0; i < hi; i++) q[n - 1 - i] = (byte) ri(2, 10);
        return q;
    }

    static class R { SAMRecord rec; GATKRead read; String ser; }
    static String serRead(GATKRead r) {
        SAMRecord s = r.convertToSAMRecord(header);
        String bi = s.getStringAttribute("BI"), bd = s.getStringAttribute("BD");
        return s.getFlags() + "|" + s.getReferenceIndex() + "|" + s.getAlignmentStart() + "|" + s.getMappingQuality() + "|" + cs(s.getCigar()) + "|" + new String(s.getReadBases()) + "|" + q33(s.getBaseQualities())
                + "|" + s.getMateReferenceIndex() + "|" + s.getMateAlignmentStart() + "|" + s.getInferredInsertSize() + "|" + (bi == null ? "~" : bi) + "|" + (bd == null ? "~" : bd);
    }
    static R randRead() { return randRead(readCigar(true, p(0.2))); }
    static R randRead(Cigar c) {
        SAMRecord s = new SAMRecord(header);
        s.setReadName("r");
        int len = c.getReadLength();
        int start = ri(1, 60);
        int flags = 0;
        boolean paired = p(0.85);
        boolean rev = p(0.5);
        if (rev) flags |= 0x10;
        if (paired) {
            flags |= 0x1;
            flags |= p(0.5) ? 0x40 : 0x80;
            if (p(0.9) != rev) flags |= 0x20;
            if (p(0.05)) flags |= 0x8;
            if (p(0.8)) flags |= 0x2;
        }
        if (p(0.03)) flags |= 0x4;
        s.setFlags(flags);
        s.setReferenceIndex(0);
        s.setAlignmentStart(start);
        s.setMappingQuality(ri(0, 60));
        s.setCigar(c);
        s.setReadBases(randBases(len, "ACGT"));
        s.setBaseQualities(randQuals(len));
        if (paired) {
            s.setMateReferenceIndex(p(0.95) ? 0 : 1);
            int ms = Math.max(p(0.03) ? 0 : 1, start + ri(-30, 30));
            s.setMateAlignmentStart(ms);
            int refLen = c.getReferenceLength();
            double x = rng.nextDouble();
            int tlen = x < 0.08 ? 0 : x < 0.6 ? (rev ? -(start + refLen - ms) : (ms + ri(5, 20) - start)) : ri(-60, 60);
            s.setInferredInsertSize(tlen);
        } else { s.setMateReferenceIndex(-1); s.setMateAlignmentStart(0); s.setInferredInsertSize(0); }
        double x = rng.nextDouble();
        if (x < 0.15) s.setAttribute("BI", q33(randQuals(len)));
        if (x > 0.05 && x < 0.2) s.setAttribute("BD", q33(randQuals(len)));
        R r = new R(); r.rec = s; r.read = new SAMRecordToGATKReadAdapter(s); r.ser = serRead(r.read);
        return r;
    }

    static void emit(String fn, Supplier<String> f, Object... args) {
        StringBuilder sb = new StringBuilder(fn);
        for (Object a : args) sb.append('\t').append(a);
        String res;
        try { res = f.get(); } catch (Throwable t) { res = "EXC"; }
        sb.append("\t->\t").append(res);
        out.println(sb);
    }
    static Object call(String name, Class<?>[] types, Object... args) {
        try { java.lang.reflect.Method m = AlignmentUtils.class.getDeclaredMethod(name, types); m.setAccessible(true); return m.invoke(null, args); }
        catch (Exception e) { throw new RuntimeException(e); }
    }
    static String res(CigarBuilder.Result r) { return cs(r.getCigar()) + "|" + r.getLeadingDeletionBasesRemoved() + "|" + r.getTrailingDeletionBasesRemoved(); }

    /** build bases consistent with cigar against ref starting at refStart; mismatches with probability mm */
    static byte[] basesFor(Cigar c, byte[] ref, int refStart, double mm, String al) {
        ByteArrayOutputStream bo = new ByteArrayOutputStream();
        int rp = refStart;
        for (CigarElement e : c.getCigarElements()) {
            CigarOperator op = e.getOperator();
            for (int i = 0; i < e.getLength(); i++) {
                if (op.consumesReadBases() && op.consumesReferenceBases()) {
                    byte b = rp < ref.length ? ref[rp] : (byte) 'A';
                    if (p(mm)) b = (byte) al.charAt(rng.nextInt(al.length()));
                    bo.write(b); rp++;
                } else if (op.consumesReadBases()) {
                    // insertion / soft clip: often copy neighbouring ref base to create repeats
                    byte b = (p(0.6) && rp > 0 && rp - 1 < ref.length) ? ref[rp - 1] : (byte) al.charAt(rng.nextInt(al.length()));
                    bo.write(b);
                } else if (op.consumesReferenceBases()) rp++;
            }
        }
        return bo.toByteArray();
    }
    static String evs(Collection<Event> es) {
        StringBuilder sb = new StringBuilder();
        for (Event e : es) sb.append(e.getStart()).append(':').append(e.getEnd()).append(':').append(e.refAllele().getBaseString()).append(':').append(e.altAllele().getBaseString()).append(';');
        return sb.toString();
    }

    public static void main(String[] a) throws Exception {
        out = new PrintStream(new BufferedOutputStream(new FileOutputStream(a[0])));
        header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("1", 100000));
        header.addSequence(new SAMSequenceRecord("2", 100000));
        int N = Integer.parseInt(a[1]);

        for (int i = 0; i < N; i++) {
            final Cigar c = p(0.5) ? wildCigar() : readCigar(true, true);
            for (boolean rm : new boolean[]{true, false})
                emit("CB", () -> res(new CigarBuilder(rm).addAll(c).makeAndRecordDeletionsRemovedResult()), rm ? 1 : 0, cs(c));
            emit("ISGOOD", () -> CigarUtils.isGood(c) ? "1" : "0", cs(c));
            emit("REVSOFT", () -> cs(CigarUtils.revertSoftClips(c)), cs(c));
            emit("CTI", () -> cs(CigarUtils.convertTerminalInsertionToSoftClip(c)), cs(c));
            emit("COUNTS", () -> CigarUtils.countUnclippedReadBases(c) + "," + CigarUtils.countAlignedBases(c) + "," + CigarUtils.countRefBasesAndClips(c.getCigarElements(), 0, c.numCigarElements())
                    + "," + CigarUtils.countRefBasesAndSoftClips(c.getCigarElements(), 0, c.numCigarElements()) + "," + cs(CigarUtils.removeClipsAndPadding(c)) + "," + cs(CigarUtils.invertCigar(c)) + "," + (CigarUtils.containsNOperator(c.getCigarElements()) ? 1 : 0), cs(c));
            emit("CCB", () -> CigarUtils.countClippedBases(c, Tail.LEFT, CigarOperator.S) + "," + CigarUtils.countClippedBases(c, Tail.LEFT, CigarOperator.H) + "," + CigarUtils.countClippedBases(c, Tail.RIGHT, CigarOperator.S) + "," + CigarUtils.countClippedBases(c, Tail.RIGHT, CigarOperator.H) + "," + CigarUtils.countClippedBases(c), cs(c));
            emit("RTD", () -> cs(AlignmentUtils.removeTrailingDeletions(c)), cs(c));
            final Cigar c2 = readCigar(true, false);
            emit("APPENDCLIP", () -> cs((Cigar) call("appendClippedElementsFromCigarToCigar", new Class<?>[]{Cigar.class, Cigar.class}, c, c2)), cs(c), cs(c2));
        }
        for (int i = 0; i < 2 * N; i++) {
            final Cigar c = p(0.15) ? wildCigar() : readCigar(true, p(0.3));
            int rl = c.getReadLength(), refl = c.getReferenceLength();
            final boolean left = p(0.5);
            final int start = left ? 0 : (p(0.05) ? ri(0, rl + 1) : ri(0, Math.max(0, rl - 1)));
            final int stop = left ? ri(1, Math.max(1, rl)) : (p(0.05) ? ri(start, rl + 2) : rl);
            final CigarOperator cop = p(0.5) ? CigarOperator.H : CigarOperator.S;
            emit("CLIPCIG", () -> cs(CigarUtils.clipCigar(c, start, stop, cop)), cs(c), start, stop, cop == CigarOperator.H ? "H" : "S");
            final int nclip = ri(0, rl + 1);
            emit("ASHIFT", () -> "" + CigarUtils.alignmentStartShift(c, nclip), cs(c), nclip);
            final int ts = ri(0, Math.max(0, refl - 1)), te = ts + ri(0, Math.max(0, refl - 1 - ts)) + (p(0.05) ? 1 : 0) - (p(0.03) ? 3 : 0);
            emit("TRIMREF", () -> res(AlignmentUtils.trimCigarByReference(c, ts, te)), cs(c), ts, te);
            final int bs = ri(0, Math.max(0, rl - 1)), be = bs + ri(0, Math.max(0, rl - 1 - bs)) + (p(0.05) ? 1 : 0);
            emit("TRIMBASES", () -> res(AlignmentUtils.trimCigarByBases(c, bs, be)), cs(c), bs, be);
            final int rs = ri(0, rl + 2);
            emit("RSORH", () -> "" + call("readStartOnReferenceHaplotype", new Class<?>[]{Cigar.class, int.class}, c, rs), cs(c), rs);
            final int off = ri(-1, rl + 1); final boolean isDel = p(0.3); final int as = ri(0, 20), locus = as + ri(0, refl + 2);
            emit("CABAO", () -> "" + AlignmentUtils.calcAlignmentByteArrayOffset(c, off, isDel, as, locus), cs(c), off, isDel ? 1 : 0, as, locus);
            final int off2 = ri(-1, rl + refl + 1);
            emit("ISINDEL", () -> AlignmentUtils.isInsideDeletion(c, off2) ? "1" : "0", cs(c), off2);
            final int dstart = ri(p(0.05) ? 0 : 1, Math.max(1, rl)), dist = ri(p(0.05) ? 0 : 1, Math.max(1, refl / 2)); final boolean back = p(0.5);
            emit("CADOR", () -> "" + CigarUtils.computeAssociatedDistOnRead(c, dstart, dist, back), cs(c), dstart, dist, back ? 1 : 0);
            final int as2 = ri(1, 50), rc = as2 + ri(-3, refl + 8);
            emit("GRIFRC", () -> { Pair<Integer, CigarOperator> pr = ReadUtils.getReadIndexForReferenceCoordinate(as2, c, rc); return pr.getLeft() + "," + (pr.getRight() == null ? "null" : "" + (char) CigarOperator.enumToCharacter(pr.getRight())); }, cs(c), as2, rc);
        }
        // applyCigarToCigar
        for (int i = 0; i < N; i++) {
            final Cigar c23 = readCigar(false, false);
            final Cigar c12;
            if (p(0.8)) {
                // read->hap cigar whose ref length is <= hap length
                int hl = c23.getReadLength();
                Cigar t = readCigar(p(0.3), false);
                int tries = 0;
                while (t.getReferenceLength() > hl && tries++ < 50) t = readCigar(p(0.3), false);
                c12 = t;
            } else { List<CigarElement> nz = new ArrayList<>(); for (CigarElement e : wildCigar().getCigarElements()) if (e.getLength() > 0) nz.add(e); c12 = new Cigar(nz); }
            emit("APPLY", () -> cs(AlignmentUtils.applyCigarToCigar(c12, c23)), cs(c12), cs(c23));
        }
        // leftAlignIndels
        for (int i = 0; i < 3 * N; i++) {
            final Cigar c = p(0.05) ? wildCigar() : readCigar(p(0.5), false);
            final int readStart = ri(0, 6);
            String al = alpha();
            final byte[] ref = randBases(readStart + c.getReferenceLength() + ri(0, 5) - (p(0.03) ? 3 : 0) , al);
            // soft clips are in the read
            final byte[] read = basesFor(c, ref, readStart, 0.05, al);
            final byte[] read2 = p(0.03) ? Arrays.copyOf(read, read.length + 1) : read;
            if (read2 != read) read2[read.length] = 'A';
            emit("LALIGN", () -> res(AlignmentUtils.leftAlignIndels(c, ref, read2, readStart)), cs(c), new String(ref), new String(read2), readStart);
        }
        // getBasesCoveringRefInterval
        for (int i = 0; i < N; i++) {
            final Cigar c = readCigar(p(0.05), p(0.1));
            final byte[] bases = randBases(c.getReadLength() + (p(0.02) ? 1 : 0), "ACGT");
            final int bsr = ri(0, 4);
            int refl = c.getReferenceLength();
            final int s = bsr + ri(p(0.05) ? -1 : 0, Math.max(0, refl - 1));
            final int e = s + ri(0, Math.max(0, bsr + refl - s + (p(0.1) ? 1 : -1)));
            emit("GBCRI", () -> { byte[] r = AlignmentUtils.getBasesCoveringRefInterval(s, e, bases, bsr, c); return r == null ? "NULL" : "[" + new String(r) + "]"; }, s, e, new String(bases), bsr, cs(c));
        }
        // read level
        for (int i = 0; i < 2 * N; i++) {
            final R r = randRead();
            final GATKRead rd = r.read;
            emit("SOFT", () -> rd.getSoftStart() + "," + rd.getSoftEnd() + "," + rd.getAdaptorBoundary() + "," + (ReadUtils.hasWellDefinedFragmentSize(rd) ? 1 : 0) + "," + rd.getUnclippedStart() + "," + rd.getUnclippedEnd() + "," + rd.getStart() + "," + rd.getEnd()
                    + "," + ReadUtils.getStrandedUnclippedStart(rd) + "," + (ReadUtils.isF1R2(rd) ? 1 : 0) + "," + (ReadUtils.isF2R1(rd) ? 1 : 0), r.ser);
            int s0 = r.rec.getAlignmentStart(), e0 = s0 + r.rec.getCigar().getReferenceLength() - 1;
            final int rs = s0 + ri(-4, Math.max(1, e0 - s0 + 4)), re = rs + ri(0, Math.max(1, e0 - rs + 4));
            emit("HCTR", () -> serRead(ReadClipper.hardClipToRegion(rd, rs, re)), r.ser, rs, re);
            emit("SCTR", () -> serRead(ReadClipper.softClipToRegionIncludingClippedBases(rd, rs, re)), r.ser, rs, re);
            final int q = ri(2, 12);
            emit("HCLQ", () -> serRead(ReadClipper.hardClipLowQualEnds(rd, (byte) q)), r.ser, q);
            emit("SCLQ", () -> serRead(ReadClipper.softClipLowQualEnds(rd, (byte) q)), r.ser, q);
            emit("REVERT", () -> serRead(ReadClipper.revertSoftClippedBases(rd)), r.ser);
            emit("HCAS", () -> serRead(ReadClipper.hardClipAdaptorSequence(rd)), r.ser);
            emit("HCSC", () -> serRead(ReadClipper.hardClipSoftClippedBases(rd)), r.ser);
            final int pos = s0 + ri(-3, e0 - s0 + 3);
            emit("HCL", () -> serRead(ReadClipper.hardClipByReferenceCoordinatesLeftTail(rd, pos)), r.ser, pos);
            emit("HCR", () -> serRead(ReadClipper.hardClipByReferenceCoordinatesRightTail(rd, pos)), r.ser, pos);
            final int l = s0 + ri(-2, e0 - s0 + 2), rr = l + ri(0, Math.max(1, e0 - l + 3));
            emit("HCB", () -> serRead(ReadClipper.hardClipBothEndsByReferenceCoordinates(rd, l, rr)), r.ser, l, rr);
            int len = rd.getLength();
            final boolean left = p(0.5);
            final int cst = left ? 0 : ri(0, len - 1), csp = left ? ri(0, len - 1) : len - 1;
            emit("SCRC", () -> serRead(ReadClipper.softClipByReadCoordinates(rd, cst, csp)), r.ser, cst, csp);
            emit("ONE2ONE", () -> { Pair<byte[], byte[]> pr = AlignmentUtils.getBasesAndBaseQualitiesAlignedOneToOne(rd); StringBuilder sb = new StringBuilder(); for (byte b : pr.getLeft()) sb.append(b).append(' '); sb.append('|'); for (byte b : pr.getRight()) sb.append(b).append(' '); return sb.toString(); }, r.ser);
            final int thr = ri(5, 30);
            emit("HQSC", () -> "" + AlignmentUtils.countHighQualitySoftClips(rd, (byte) thr), r.ser, thr);
            final int bpos = s0 + ri(-3, e0 - s0 + 3);
            emit("BASEAT", () -> { Optional<Byte> b = ReadUtils.getReadBaseAtReferenceCoordinate(rd, bpos); Optional<Byte> qq = ReadUtils.getReadBaseQualityAtReferenceCoordinate(rd, bpos); return (b.isPresent() ? "" + b.get() : "none") + "," + (qq.isPresent() ? "" + qq.get() : "none") + "," + (ReadUtils.isBaseInsideAdaptor(rd, bpos) ? 1 : 0); }, r.ser, bpos);
            final byte[] ref = randBases(Math.max(0, r.rec.getCigar().getReferenceLength() + ri(-2, 6)), "ACGT");
            final int refIndex = ri(0, 3);
            final int sor = ri(0, 4), nb = ri(0, len);
            emit("MMC", () -> { AlignmentUtils.MismatchCount mc = AlignmentUtils.getMismatchCount(rd, ref, refIndex, sor, nb); return mc.numMismatches + "," + mc.mismatchQualities; }, r.ser, "[" + new String(ref) + "]", refIndex, sor, nb);
        }
        // haplotypes / events
        for (int i = 0; i < 2 * N; i++) {
            final Cigar c = readCigar(p(0.1), false);
            final int asw = ri(0, 5) - (p(0.02) ? 6 : 0);
            String al = p(0.3) ? "ACGTN" : "ACGT";
            final byte[] ref = randBases(Math.max(0, asw) + c.getReferenceLength() + ri(0, 4), al);
            final byte[] bases = basesFor(c, ref, Math.max(0, asw), p(0.5) ? 0.25 : 0.05, "ACGT");
            final int locStart = ri(1, 1000);
            final int mnp = p(0.5) ? 1 : ri(0, 3);
            final Supplier<Haplotype> mk = () -> { Haplotype h = new Haplotype(bases, false); h.setAlignmentStartHapwrtRef(asw); h.setCigar(c); return h; };
            final SimpleInterval refLoc = new SimpleInterval("1", locStart, locStart + Math.max(0, ref.length - 1));
            emit("EVENTS", () -> { EventMap em = EventMap.fromHaplotype(mk.get(), ref, refLoc, mnp); return "[" + evs(em.getEvents()) + "]"; }, cs(c), "[" + new String(ref) + "]", "[" + new String(bases) + "]", asw, locStart, mnp);
            final int ol = locStart + ri(0, ref.length);
            emit("OVL", () -> { EventMap em = EventMap.fromHaplotype(mk.get(), ref, refLoc, mnp); return "[" + evs(em.getOverlappingEvents(ol)) + "]"; }, cs(c), "[" + new String(ref) + "]", "[" + new String(bases) + "]", asw, locStart, mnp, ol);
        }
        for (int i = 0; i < 2 * N; i++) {
            final Cigar c = readCigar(false, false);
            final byte[] bases = randBases(c.getReadLength(), "ACGT");
            final int refl = c.getReferenceLength();
            final int locStart = ri(1, 1000), asw = ri(0, 9);
            final boolean isRef = p(0.2);
            final SimpleInterval loc = new SimpleInterval("1", locStart, locStart + refl - 1);
            final int ts = locStart + ri(0, refl - 1) - (p(0.02) ? 2 : 0), te = Math.min(locStart + refl - 1, ts + ri(0, refl)) + (p(0.02) ? 1 : 0);
            final double score = rng.nextInt(100) / 4.0;
            final int kmer = ri(10, 25);
            final Supplier<Haplotype> mk = () -> { Haplotype h = new Haplotype(bases, isRef); h.setCigar(c); h.setGenomeLocation(loc); h.setAlignmentStartHapwrtRef(asw); h.setScore(score); h.setKmerSize(kmer); return h; };
            emit("TRIM", () -> { Haplotype t = mk.get().trim(new SimpleInterval("1", ts, te)); if (t == null) return "NULL"; return new String(t.getBases()) + "|" + cs(t.getCigar()) + "|" + t.getStart() + "|" + t.getEnd() + "|" + t.getAlignmentStartHapwrtRef() + "|" + (t.isReference() ? 1 : 0) + "|" + t.getScore() + "|" + t.getKmerSize(); },
                    cs(c), new String(bases), locStart, asw, isRef ? 1 : 0, score, kmer, ts, te);
            emit("HASH", () -> "" + mk.get().hashCode(), new String(bases));
            final byte[] ra = randBases(ri(1, 4), "ACGT"), aa = randBases(ri(1, 4), "ACGT");
            final int il = locStart + ri(-2, refl + 1);
            emit("INS", () -> { Haplotype t = mk.get().insertAllele(Allele.create(ra, true), Allele.create(aa, false), il); return t == null ? "NULL" : new String(t.getBases()); }, cs(c), new String(bases), locStart, new String(ra), new String(aa), il);
        }
        for (int i = 0; i < N; i++) {
            String al = alpha();
            final byte[] ra = randBases(ri(1, 5), al), aa = p(0.1) ? ra.clone() : randBases(ri(1, 5), al);
            if (p(0.2)) aa[0] = (byte) Character.toLowerCase(aa[0]);
            final int st = ri(1, 1000);
            emit("EVENT", () -> { Event e = new Event("1", st, Allele.create(ra, true), Allele.create(aa, false)); return e.getStart() + ":" + e.getEnd() + ":" + e.refAllele().getBaseString() + ":" + e.altAllele().getBaseString() + ":" + (e.isSNP() ? 1 : 0) + (e.isIndel() ? 1 : 0) + (e.isSimpleInsertion() ? 1 : 0) + (e.isSimpleDeletion() ? 1 : 0) + (e.isMNP() ? 1 : 0); }, st, new String(ra), new String(aa));
        }
        // makeCompoundEvents via EventMap.of, comparators
        for (int i = 0; i < N; i++) {
            final int st = ri(1, 1000);
            final Supplier<Event> mkEv = () -> {
                double x = rng.nextDouble();
                byte[] rb = randBases(1, "AC");
                if (x < 0.35) { byte[] ab = randBases(1, "GT"); return new Event("1", st, Allele.create(rb, true), Allele.create(ab, false)); }
                else if (x < 0.65) { byte[] ab = randBases(ri(2, 4), "ACGT"); ab[0] = rb[0]; return new Event("1", st, Allele.create(rb, true), Allele.create(ab, false)); }
                else if (x < 0.95) { byte[] full = randBases(ri(2, 4), "ACGT"); full[0] = rb[0]; return new Event("1", st, Allele.create(full, true), Allele.create(rb, false)); }
                else { byte[] r2 = randBases(2, "AC"), a2 = randBases(2, "GT"); return new Event("1", st, Allele.create(r2, true), Allele.create(a2, false)); }
            };
            final Event e1 = mkEv.get(), e2 = mkEv.get();
            emit("COMPOUND", () -> "[" + evs(EventMap.of(e1, e2).getEvents()) + "]", st, e1.refAllele().getBaseString(), e1.altAllele().getBaseString(), e2.refAllele().getBaseString(), e2.altAllele().getBaseString());
            final Event e3 = new Event("1", st + ri(0, 1), e2.refAllele(), e2.altAllele());
            emit("EVCMP", () -> "" + Integer.signum(org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AssemblyResultSet.HAPLOTYPE_EVENT_COMPARATOR.compare(e1, e3)) + "," + (e1.equals(e3) ? 1 : 0),
                    e1.getStart(), e1.refAllele().getBaseString(), e1.altAllele().getBaseString(), e3.getStart(), e3.refAllele().getBaseString(), e3.altAllele().getBaseString());
            final byte[] h1 = randBases(ri(1, 5), "AC"), h2 = p(0.2) ? h1.clone() : randBases(ri(1, 5), "AC");
            final boolean r1 = p(0.2), r2 = p(0.2);
            emit("HAPCMP", () -> { Haplotype x1 = new Haplotype(h1, r1), x2 = new Haplotype(h2, r2); return Integer.signum(Haplotype.SIZE_AND_BASE_ORDER.compare(x1, x2)) + "," + (x1.equals(x2) ? 1 : 0); }, new String(h1), r1 ? 1 : 0, new String(h2), r2 ? 1 : 0);
        }
        // createReadAlignedToRef with the real Java Smith-Waterman; the SW result is recorded as an input
        final org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanJavaAligner sw = org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanJavaAligner.getInstance();
        final org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters swp = org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAlignmentConstants.ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS;
        for (int i = 0; i < 2 * N; i++) {
            String al = p(0.3) ? "AC" : "ACGT";
            final int refLen = ri(50, 90);
            final byte[] ref = randBases(refLen, al);
            final int asw = p(0.7) ? 0 : ri(1, 4);
            // haplotype cigar covering ref[asw..]
            List<CigarElement> l = new ArrayList<>();
            int remaining = refLen - asw;
            while (remaining > 0) {
                int m = Math.min(remaining, ri(5, 30));
                l.add(new CigarElement(m, CigarOperator.M)); remaining -= m;
                if (remaining > 4 && p(0.7)) {
                    if (p(0.5)) l.add(new CigarElement(ri(1, 5), CigarOperator.I));
                    else { int d = ri(1, Math.min(4, remaining - 2)); l.add(new CigarElement(d, CigarOperator.D)); remaining -= d; }
                }
            }
            final Cigar hc = new Cigar(l);
            final byte[] hapBases = basesFor(hc, ref, asw, 0.03, al);
            final int rlen = ri(8, Math.min(40, hapBases.length));
            final int off = ri(0, hapBases.length - rlen);
            byte[] core = Arrays.copyOfRange(hapBases, off, off + rlen);
            for (int k = 0; k < core.length; k++) if (p(0.03)) core[k] = (byte) al.charAt(rng.nextInt(al.length()));
            if (p(0.25) && core.length > 12) { // read-specific indel
                int pos = ri(4, core.length - 5); int n = ri(1, 3);
                ByteArrayOutputStream bo = new ByteArrayOutputStream();
                bo.write(core, 0, pos);
                if (p(0.5)) { byte[] ins = randBases(n, al); bo.write(ins, 0, n); bo.write(core, pos, core.length - pos); }
                else bo.write(core, pos + n, core.length - pos - n);
                core = bo.toByteArray();
            }
            int ls = p(0.3) ? ri(1, 5) : 0, rsft = p(0.3) ? ri(1, 5) : 0, lh = p(0.1) ? ri(1, 3) : 0, rh = p(0.1) ? ri(1, 3) : 0;
            List<CigarElement> rl = new ArrayList<>();
            if (lh > 0) rl.add(new CigarElement(lh, CigarOperator.H));
            if (ls > 0) rl.add(new CigarElement(ls, CigarOperator.S));
            rl.add(new CigarElement(core.length, CigarOperator.M));
            if (rsft > 0) rl.add(new CigarElement(rsft, CigarOperator.S));
            if (rh > 0) rl.add(new CigarElement(rh, CigarOperator.H));
            ByteArrayOutputStream bo = new ByteArrayOutputStream();
            byte[] x1 = randBases(ls, "ACGT"), x2 = randBases(rsft, "ACGT");
            bo.write(x1, 0, ls); bo.write(core, 0, core.length); bo.write(x2, 0, rsft);
            final R r = randRead(new Cigar(rl));
            r.rec.setReadBases(bo.toByteArray());
            r.rec.setReadUnmappedFlag(false);
            final GATKRead rd = new SAMRecordToGATKReadAdapter(r.rec);
            final String ser = serRead(rd);
            final int referenceStart = ri(1, 1000);
            final String[] swres = new String[]{"?", "?"};
            try {
                GATKRead noSoft = ReadClipper.hardClipSoftClippedBases(rd);
                var aln = sw.align(hapBases, noSoft.getBases(), swp, org.broadinstitute.gatk.nativebindings.smithwaterman.SWOverhangStrategy.SOFTCLIP);
                swres[0] = "" + aln.getAlignmentOffset(); swres[1] = cs(aln.getCigar());
            } catch (Throwable t) { continue; }
            emit("CRAR", () -> { Haplotype h = new Haplotype(hapBases, false, asw, hc); Haplotype rh2 = new Haplotype(ref, true, 0, new Cigar(Collections.singletonList(new CigarElement(ref.length, CigarOperator.M))));
                return serRead(AlignmentUtils.createReadAlignedToRef(rd, h, rh2, referenceStart, true, sw, swp)); }, ser, new String(hapBases), cs(hc), asw, new String(ref), referenceStart, swres[0], swres[1]);
        }
        out.close();
    }
}

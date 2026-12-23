// Generates tests/data/enggen.txt by running the real GATK 4.6.1.0 PairHMMLikelihoodCalculationEngine (LOGLESS_CACHING)
// and ReadLikelihoodCalculationEngine.findTandemRepeatUnits on synthetic data:
//   java -cp gatk-package-4.6.1.0-local.jar EngGen.java <out.txt> <nCases> <seed>
import htsjdk.samtools.SAMFileHeader;
import org.apache.commons.lang3.tuple.Pair;
import org.broadinstitute.gatk.nativebindings.pairhmm.PairHMMNativeArguments;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.*;
import org.broadinstitute.hellbender.utils.QualityUtils;
import org.broadinstitute.hellbender.utils.genotyper.*;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.pairhmm.PairHMM;
import org.broadinstitute.hellbender.utils.read.*;

import java.io.*;
import java.util.*;

public class EngGen {
    static Random rnd;
    static final byte[] B = {'A', 'C', 'G', 'T'};
    static String hex(double d) { return Long.toHexString(Double.doubleToRawLongBits(d)); }

    static byte[] randomSeq(int len) {
        final ByteArrayOutputStream o = new ByteArrayOutputStream();
        while (o.size() < len) {
            final int kind = rnd.nextInt(6);
            if (kind < 3) { for (int i = 0, n = 1 + rnd.nextInt(12); i < n; i++) o.write(B[rnd.nextInt(4)]); }
            else if (kind == 3) { final byte b = B[rnd.nextInt(4)]; for (int i = 0, n = 2 + rnd.nextInt(25); i < n; i++) o.write(b); }
            else { // STR
                final int ul = 2 + rnd.nextInt(8); final byte[] u = new byte[ul];
                for (int i = 0; i < ul; i++) u[i] = B[rnd.nextInt(4)];
                for (int i = 0, n = 2 + rnd.nextInt(12); i < n; i++) o.write(u, 0, ul);
                if (rnd.nextBoolean()) o.write(u, 0, rnd.nextInt(ul));
            }
        }
        return Arrays.copyOf(o.toByteArray(), len);
    }

    static byte[] mutate(byte[] s) {
        final ByteArrayOutputStream o = new ByteArrayOutputStream();
        final int nMut = 1 + rnd.nextInt(3);
        final Set<Integer> pos = new HashSet<>();
        for (int i = 0; i < nMut; i++) pos.add(rnd.nextInt(s.length));
        for (int i = 0; i < s.length; i++) {
            if (pos.contains(i)) {
                final int k = rnd.nextInt(3);
                if (k == 0) o.write(B[rnd.nextInt(4)]);
                else if (k == 1) { o.write(s[i]); for (int j = 0, n = 1 + rnd.nextInt(6); j < n; j++) o.write(rnd.nextBoolean() ? s[i] : B[rnd.nextInt(4)]); }
                else { i += rnd.nextInt(6); }
            } else o.write(s[i]);
        }
        return o.size() == 0 ? s : o.toByteArray();
    }

    public static void main(String[] args) throws Exception {
        final PrintWriter out = new PrintWriter(new BufferedWriter(new FileWriter(args[0])));
        final int nCases = Integer.parseInt(args[1]);
        rnd = new Random(Long.parseLong(args[2]));
        final SAMFileHeader header = ArtificialReadUtils.createArtificialSamHeader(1, 1, 1000000);

        // findTandemRepeatUnits
        for (int c = 0; c < nCases * 4; c++) {
            final byte[] s = randomSeq(1 + rnd.nextInt(c % 7 == 0 ? 6 : 120));
            if (rnd.nextInt(10) == 0) s[rnd.nextInt(s.length)] = 'N';
            final StringBuilder sb = new StringBuilder("T " + new String(s));
            for (int off = 0; off < s.length; off++) {
                final Pair<byte[], Integer> p = ReadLikelihoodCalculationEngine.findTandemRepeatUnits(s, off);
                sb.append(' ').append(new String(p.getLeft())).append(' ').append(p.getRight());
            }
            out.println(sb);
        }

        final PairHMMLikelihoodCalculationEngine.PCRErrorModel[] models = PairHMMLikelihoodCalculationEngine.PCRErrorModel.values();
        for (int c = 0; c < nCases; c++) {
            final boolean defaults = c % 3 != 0;
            final int gcp = defaults ? 10 : 1 + rnd.nextInt(40);
            final int phredMis = defaults ? 45 : (rnd.nextInt(5) == 0 ? -1 : 1 + rnd.nextInt(60));
            final PairHMMLikelihoodCalculationEngine.PCRErrorModel model = defaults ? PairHMMLikelihoodCalculationEngine.PCRErrorModel.CONSERVATIVE : models[rnd.nextInt(models.length)];
            final int bqThr = defaults ? 18 : 6 + rnd.nextInt(30);
            final double errRate = defaults ? 0.02 : rnd.nextDouble() * 0.05;
            final boolean sym = defaults || rnd.nextBoolean();
            final boolean disableCap = !defaults && rnd.nextBoolean();
            final double log10mis = phredMis < 0 ? Double.NEGATIVE_INFINITY : QualityUtils.qualToErrorProbLog10(phredMis);
            final PairHMMLikelihoodCalculationEngine engine = new PairHMMLikelihoodCalculationEngine((byte) gcp, null, new PairHMMNativeArguments(), PairHMM.Implementation.LOGLESS_CACHING, null,
                    log10mis, model, (byte) bqThr, false, 1.0, errRate, sym, disableCap, true);

            final int hapLen = 20 + rnd.nextInt(250);
            final byte[] ref = randomSeq(hapLen);
            final int nHaps = 1 + rnd.nextInt(6);
            final List<Haplotype> haps = new ArrayList<>();
            final Set<String> seen = new HashSet<>();
            haps.add(new Haplotype(ref, true)); seen.add(new String(ref));
            while (haps.size() < nHaps) { final byte[] m = mutate(ref); if (seen.add(new String(m))) haps.add(new Haplotype(m, false)); }
            // the reference is not always first
            if (rnd.nextBoolean()) Collections.swap(haps, 0, rnd.nextInt(nHaps));
            final int nSamples = 1 + rnd.nextInt(2);
            final List<String> samples = new ArrayList<>();
            for (int s = 0; s < nSamples; s++) samples.add("S" + s);
            out.println("CASE " + c + " " + gcp + " " + phredMis + " " + model.name() + " " + bqThr + " " + hex(errRate) + " " + (sym ? 1 : 0) + " " + (disableCap ? 1 : 0) + " " + nHaps + " " + nSamples);
            for (final Haplotype h : haps) out.println("H " + (h.isReference() ? 1 : 0) + " " + new String(h.getBases()));
            final Map<String, List<GATKRead>> reads = new HashMap<>();
            final List<IdentityHashMap<GATKRead, Integer>> index = new ArrayList<>();
            for (int s = 0; s < nSamples; s++) {
                final int n = rnd.nextInt(25);
                final List<GATKRead> l = new ArrayList<>();
                final IdentityHashMap<GATKRead, Integer> idx = new IdentityHashMap<>();
                out.println("S " + n);
                for (int i = 0; i < n; i++) {
                    final byte[] src = rnd.nextInt(8) == 0 ? randomSeq(hapLen) : haps.get(rnd.nextInt(nHaps)).getBases();
                    final int len = Math.min(src.length, 10 + rnd.nextInt(140));
                    final int st = rnd.nextInt(src.length - len + 1);
                    final byte[] bases = Arrays.copyOfRange(src, st, st + len);
                    final byte[] quals = new byte[len];
                    final int qmode = rnd.nextInt(5);
                    for (int j = 0; j < len; j++) {
                        quals[j] = (byte) (qmode == 0 ? rnd.nextInt(94) : qmode == 1 ? 2 + rnd.nextInt(25) : 20 + rnd.nextInt(22));
                        // sequencing errors
                        if (rnd.nextInt(qmode == 4 ? 12 : 60) == 0) bases[j] = rnd.nextInt(20) == 0 ? (byte) 'N' : B[rnd.nextInt(4)];
                    }
                    final GATKRead r = ArtificialReadUtils.createArtificialRead(header, "r" + s + "_" + i, 0, 1000 + st, bases, quals, len + "M");
                    final int mq = rnd.nextInt(6);
                    final int mapq = mq == 0 ? rnd.nextInt(20) : mq == 1 ? 255 : mq == 2 ? 20 + rnd.nextInt(10) : 60;
                    r.setMappingQuality(mapq);
                    String bi = "*", bd = "*";
                    if (rnd.nextInt(4) == 0) {
                        final byte[] iq = new byte[len], dq = new byte[len];
                        for (int j = 0; j < len; j++) { iq[j] = (byte) (rnd.nextInt(10) == 0 ? rnd.nextInt(8) : 20 + rnd.nextInt(30)); dq[j] = (byte) (rnd.nextInt(10) == 0 ? rnd.nextInt(8) : 20 + rnd.nextInt(30)); }
                        ReadUtils.setInsertionBaseQualities(r, iq);
                        ReadUtils.setDeletionBaseQualities(r, dq);
                        bi = htsjdk.samtools.SAMUtils.phredToFastq(iq); bd = htsjdk.samtools.SAMUtils.phredToFastq(dq);
                    }
                    l.add(r); idx.put(r, i);
                    out.println("R " + mapq + " " + new String(bases) + " " + htsjdk.samtools.SAMUtils.phredToFastq(quals) + " " + bi + " " + bd);
                }
                reads.put(samples.get(s), l);
                index.add(idx);
            }
            final AlleleLikelihoods<GATKRead, Haplotype> lk = engine.computeReadLikelihoods(haps, null, new IndexedSampleList(samples), reads, true);
            for (int s = 0; s < nSamples; s++) {
                final LikelihoodMatrix<GATKRead, Haplotype> m = lk.sampleMatrix(s);
                out.println("OUT " + m.evidenceCount());
                for (int r = 0; r < m.evidenceCount(); r++) {
                    final byte[] hq = (byte[]) m.getEvidence(r).getTransientAttribute(PairHMMLikelihoodCalculationEngine.HMM_BASE_QUALITIES_TAG);
                    final StringBuilder sb = new StringBuilder("O " + index.get(s).get(m.getEvidence(r)) + " " + htsjdk.samtools.SAMUtils.phredToFastq(hq));
                    for (int a = 0; a < nHaps; a++) sb.append(' ').append(hex(m.get(a, r)));
                    out.println(sb);
                }
                final StringBuilder sb = new StringBuilder("F");
                for (final GATKRead f : lk.filteredSampleEvidence(s)) sb.append(' ').append(index.get(s).get(f));
                out.println(sb);
            }
            engine.close();
        }
        out.println("DONE");
        out.close();
    }
}

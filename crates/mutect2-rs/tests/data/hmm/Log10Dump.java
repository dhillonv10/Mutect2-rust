package org.broadinstitute.hellbender.utils.pairhmm;

/** Prints Log10PairHMM results (EXACT and ORIGINAL) for pseudo-random reads and haplotypes, one instance each,
 *  called in sequence as PairHMM.computeLog10Likelihoods does (recacheReadValues = true). */
public class Log10Dump {
    static long state = 0x2545F4914F6CDD1DL;
    static int next(int bound) { state ^= state << 13; state ^= state >>> 7; state ^= state << 17; return (int) ((state >>> 11) % bound); }
    static byte[] quals(int n, int lo, int hi) { byte[] q = new byte[n]; for (int i = 0; i < n; i++) q[i] = (byte) (lo + next(hi - lo + 1)); return q; }
    static String hex(byte[] b) { StringBuilder s = new StringBuilder(); for (byte x : b) s.append(String.format("%02x", x)); return s.toString(); }
    public static void main(String[] a) {
        final int cases = Integer.parseInt(a[0]);
        final byte[] alphabet = "ACGT".getBytes();
        Log10PairHMM exact = new Log10PairHMM(true), original = new Log10PairHMM(false);
        exact.initialize(80, 160); original.initialize(80, 160);
        byte[] hap = null;
        for (int c = 0; c < cases; c++) {
            if (hap == null || next(3) == 0) {
                // a new haplotype: sometimes of the same length as the last one, sometimes with repeats and Ns
                int len = (hap != null && next(2) == 0) ? hap.length : 1 + next(150);
                hap = new byte[len];
                int period = 1 + next(6); boolean rep = next(4) == 0;
                for (int i = 0; i < len; i++) hap[i] = (rep && i >= period) ? hap[i - period] : alphabet[next(4)];
                if (next(8) == 0) hap[next(len)] = 'N';
            }
            int n = 1 + next(70);
            byte[] read = new byte[n];
            int start = next(hap.length);
            for (int i = 0; i < n; i++) {
                int r = next(100);
                read[i] = (r < 85 && start + i < hap.length) ? hap[start + i] : alphabet[next(4)];
                if (r == 99) read[i] = 'N';
                if (r == 98) start += next(3) - 1;
            }
            byte[] q = quals(n, 6, 60), ins = quals(n, 5, 60), del = quals(n, 5, 60), gcp = quals(n, 3, 30);
            if (next(5) == 0) { java.util.Arrays.fill(ins, (byte) 45); java.util.Arrays.fill(del, (byte) 45); java.util.Arrays.fill(gcp, (byte) 10); }
            double e = exact.computeReadLikelihoodGivenHaplotypeLog10(hap, read, q, ins, del, gcp, true, null);
            double o = original.computeReadLikelihoodGivenHaplotypeLog10(hap, read, q, ins, del, gcp, true, null);
            System.out.println(new String(hap) + "\t" + new String(read) + "\t" + hex(q) + "\t" + hex(ins) + "\t" + hex(del) + "\t" + hex(gcp)
                    + "\t" + String.format("%016x", Double.doubleToRawLongBits(e)) + "\t" + String.format("%016x", Double.doubleToRawLongBits(o)));
        }
    }
}

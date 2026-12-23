// Speed of the GATK 4.6.1.0 implementations on the workloads of the Rust micro benchmarks
// (tests/java_hmm.rs `bench_pairhmm_cells_per_second`, tests/java_sw.rs `bench_smith_waterman`).
//   java -cp gatk-package-4.6.1.0-local.jar crates/m2-math/tests/java/Bench.java
import java.lang.reflect.Method;
import java.util.*;
import org.broadinstitute.gatk.nativebindings.pairhmm.*;
import org.broadinstitute.gatk.nativebindings.smithwaterman.*;
import org.broadinstitute.hellbender.utils.pairhmm.*;
import org.broadinstitute.hellbender.utils.smithwaterman.*;
import org.broadinstitute.hellbender.utils.read.CigarBuilder;

public class Bench {
    static final byte[] B = {'A', 'C', 'G', 'T'};
    public static void main(String[] a) throws Exception { hmm(); sw(); }

    static void hmm() throws Exception {
        Random r = new Random(7);
        int nReads = 1000, nHaps = 16;
        byte[] base = new byte[420]; for (int i = 0; i < 420; i++) base[i] = B[r.nextInt(4)];
        HaplotypeDataHolder[] haps = new HaplotypeDataHolder[nHaps];
        long hapSum = 0;
        for (int k = 0; k < nHaps; k++) { byte[] h = Arrays.copyOf(base, 300 + 8 * k); for (int j = 0; j < k; j++) h[r.nextInt(h.length)] = B[r.nextInt(4)];
            haps[k] = new HaplotypeDataHolder(); haps[k].haplotypeBases = h; hapSum += h.length; }
        ReadDataHolder[] reads = new ReadDataHolder[nReads];
        for (int k = 0; k < nReads; k++) { int L = 151, start = r.nextInt(140); ReadDataHolder d = new ReadDataHolder();
            d.readBases = new byte[L]; d.readQuals = new byte[L]; d.insertionGOP = new byte[L]; d.deletionGOP = new byte[L]; d.overallGCP = new byte[L];
            for (int i = 0; i < L; i++) d.readBases[i] = r.nextInt(100) == 0 ? B[r.nextInt(4)] : base[start + i];
            for (int i = 0; i < L; i++) { d.readQuals[i] = (byte) (r.nextInt(20) == 0 ? 6 : 20 + r.nextInt(20)); d.insertionGOP[i] = 45; d.deletionGOP[i] = 45; d.overallGCP[i] = 10; }
            reads[k] = d; }
        double cells = 151.0 * nReads * hapSum;
        System.out.printf("PairHMM workload: %.1f M cells per pass%n", cells / 1e6);
        Method m = PairHMM.class.getDeclaredMethod("computeReadLikelihoodGivenHaplotypeLog10", byte[].class, byte[].class, byte[].class, byte[].class, byte[].class, byte[].class, boolean.class, byte[].class);
        m.setAccessible(true);
        LoglessPairHMM java = new LoglessPairHMM(); java.initialize(151, 420);
        for (int rep = 0; rep < 4; rep++) {
            long t = System.nanoTime(); double s = 0;
            // as PairHMM.computeLog10Likelihoods does: recache read values for the first haplotype of each read only
            for (ReadDataHolder d : reads) for (int h = 0; h < nHaps; h++)
                s += (Double) m.invoke(java, haps[h].haplotypeBases, d.readBases, d.readQuals, d.insertionGOP, d.deletionGOP, d.overallGCP, h == 0, h + 1 < nHaps ? haps[h + 1].haplotypeBases : null);
            System.out.printf("Java LoglessPairHMM (with haplotype-prefix caching): %.1f M cells/s (checksum %.6f)%n", cells / ((System.nanoTime() - t) / 1e3), s);
        }
        com.intel.gkl.pairhmm.IntelPairHmm nat = new com.intel.gkl.pairhmm.IntelPairHmm();
        if (!nat.load(null)) { System.out.println("native pairhmm unavailable"); return; }
        for (int threads : new int[]{1, 4}) for (boolean dbl : new boolean[]{false, true}) {
            PairHMMNativeArguments args = new PairHMMNativeArguments(); args.maxNumberOfThreads = threads; args.useDoublePrecision = dbl; nat.initialize(args);
            double best = 0, s = 0; double[] out = new double[nReads * nHaps];
            for (int rep = 0; rep < 4; rep++) { long t = System.nanoTime(); nat.computeLikelihoods(reads, haps, out); best = Math.max(best, cells / ((System.nanoTime() - t) / 1e3)); }
            for (double v : out) s += v;
            System.out.printf("GKL native IntelPairHmm threads=%d double=%b: %.1f M cells/s (checksum %.6f)%n", threads, dbl, best, s);
        }
    }

    static void sw() {
        Random r = new Random(11);
        int n = 2000;
        byte[][] refs = new byte[n][], alts = new byte[n][];
        double cells = 0;
        for (int i = 0; i < n; i++) {
            int rl = 300 + r.nextInt(200);
            byte[] ref = new byte[rl]; for (int j = 0; j < rl; j++) ref[j] = B[r.nextInt(4)];
            // haplotype-like alternate: the reference with a few SNVs and one deletion
            byte[] alt = new byte[rl - 5]; int del = 50 + r.nextInt(rl - 100);
            for (int j = 0; j < alt.length; j++) { alt[j] = ref[j < del ? j : j + 5]; if (r.nextInt(100) == 0) alt[j] = B[r.nextInt(4)]; }
            refs[i] = ref; alts[i] = alt; cells += (double) rl * alt.length;
        }
        System.out.printf("SW workload: %d alignments, %.1f M cells per pass%n", n, cells / 1e6);
        SmithWatermanAligner java = SmithWatermanJavaAligner.getInstance();
        SmithWatermanAligner nat = null;
        try { nat = new SmithWatermanIntelAligner(); } catch (Throwable t) { System.out.println("native SW unavailable"); }
        SWParameters p = SmithWatermanAlignmentConstants.NEW_SW_PARAMETERS;
        for (SmithWatermanAligner al : new SmithWatermanAligner[]{java, nat}) {
            if (al == null) continue;
            double best = 0; long chk = 0;
            for (int rep = 0; rep < 4; rep++) { long t = System.nanoTime(); chk = 0;
                for (int i = 0; i < n; i++) { SmithWatermanAlignment x = al.align(refs[i], alts[i], p, SWOverhangStrategy.SOFTCLIP); chk += x.getAlignmentOffset() + x.getCigar().numCigarElements(); }
                best = Math.max(best, cells / ((System.nanoTime() - t) / 1e3)); }
            System.out.printf("%s: %.1f M cells/s (checksum %d)%n", al.getClass().getSimpleName(), best, chk);
        }
    }
}

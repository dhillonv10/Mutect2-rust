// Generates the fixture for tests/allele_likelihoods_java.rs by running the real GATK 4.6.1.0 classes:
//   java -cp gatk-package-4.6.1.0-local.jar AlGen.java <names.txt> <out.txt> <nCases> <seed> [maxBigSampleSize]
// names.txt: real read names, one per line (used as grouping keys).
import htsjdk.samtools.SAMFileHeader;
import htsjdk.variant.variantcontext.Allele;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.genotyper.*;
import org.broadinstitute.hellbender.utils.read.*;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.function.Function;

public class AlGen {
    static Random rnd;
    static int BIG = 600;
    static PrintWriter out;
    static String hex(double d) { return Long.toHexString(Double.doubleToRawLongBits(d)); }

    static String alleleBases(int i) {
        final StringBuilder sb = new StringBuilder("A");
        final char[] b = {'A', 'C', 'G', 'T'};
        for (int k = 0; k < 4; k++) { sb.append(b[i & 3]); i >>= 2; }
        return sb.toString();
    }

    // names whose HashMap bucket index (in tables of up to 64 buckets) is one of two values: forces long bins,
    // the small-table "treeify means resize" rule, and real treeification in larger tables
    static String collidingName() {
        final String chars = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789:_";
        while (true) {
            final int len = 3 + rnd.nextInt(6);
            final StringBuilder sb = new StringBuilder();
            for (int i = 0; i < len; i++) sb.append(chars.charAt(rnd.nextInt(chars.length())));
            final int h = sb.toString().hashCode();
            final int b = (h ^ (h >>> 16)) & 63;
            if (b == 5 || b == 17) return sb.toString();
        }
    }

    static double randomValue(int mode) {
        switch (mode) {
            case 0: return -rnd.nextDouble() * 20;
            case 1: return -rnd.nextInt(8) * 0.1;                 // many ties and near-threshold differences
            case 2: return rnd.nextInt(10) == 0 ? Double.NEGATIVE_INFINITY : -rnd.nextInt(5) * 0.23;
            default: return -rnd.nextDouble() * 0.6;               // around the informative thresholds
        }
    }

    static AlleleLikelihoods<GATKRead, Allele> make(List<String> samples, List<Allele> alleles, List<List<GATKRead>> ev, double[][][] vals) {
        final Map<String, List<GATKRead>> m = new HashMap<>();
        for (int s = 0; s < samples.size(); s++) m.put(samples.get(s), ev.get(s));
        final AlleleLikelihoods<GATKRead, Allele> lk = new AlleleLikelihoods<>(new IndexedSampleList(samples), new IndexedAlleleList<>(alleles), m);
        for (int s = 0; s < samples.size(); s++) {
            final LikelihoodMatrix<GATKRead, Allele> mat = lk.sampleMatrix(s);
            for (int a = 0; a < alleles.size(); a++) for (int r = 0; r < ev.get(s).size(); r++) mat.set(a, r, vals[s][a][r]);
        }
        return lk;
    }

    static <E extends htsjdk.samtools.util.Locatable> void dumpMatrix(AlleleLikelihoods<E, ? extends Allele> lk) {
        for (int s = 0; s < lk.numberOfSamples(); s++) {
            final LikelihoodMatrix<E, ? extends Allele> mat = lk.sampleMatrix(s);
            for (int a = 0; a < mat.numberOfAlleles(); a++) {
                final StringBuilder sb = new StringBuilder("V");
                for (int r = 0; r < mat.evidenceCount(); r++) sb.append(' ').append(hex(mat.get(a, r)));
                out.println(sb);
            }
        }
    }

    static void dumpEvidence(String tag, AlleleLikelihoods<GATKRead, ? extends Allele> lk, List<IdentityHashMap<GATKRead, Integer>> index, boolean filtered) {
        for (int s = 0; s < lk.numberOfSamples(); s++) {
            final StringBuilder sb = new StringBuilder(tag);
            for (final GATKRead r : filtered ? lk.filteredSampleEvidence(s) : lk.sampleEvidence(s)) sb.append(' ').append(index.get(s).get(r));
            out.println(sb);
        }
    }

    public static void main(String[] args) throws Exception {
        final List<String> names = Files.readAllLines(Paths.get(args[0]));
        out = new PrintWriter(new BufferedWriter(new FileWriter(args[1])));
        final int nCases = Integer.parseInt(args[2]);
        rnd = new Random(Long.parseLong(args[3]));
        if (args.length > 4) BIG = Integer.parseInt(args[4]);
        final SAMFileHeader header = ArtificialReadUtils.createArtificialSamHeader(2, 1, 1000000);
        for (int c = 0; c < nCases; c++) {
            final int nSamples = 1 + rnd.nextInt(3);
            final int nAlleles = 1 + rnd.nextInt(c % 10 == 0 ? 12 : 5);
            final int refIdx = rnd.nextInt(5) == 0 ? -1 : rnd.nextInt(nAlleles);
            final int mode = rnd.nextInt(4);
            final List<String> samples = new ArrayList<>();
            final List<Allele> alleles = new ArrayList<>();
            for (int s = 0; s < nSamples; s++) samples.add("S" + s);
            for (int a = 0; a < nAlleles; a++) alleles.add(Allele.create(alleleBases(a), a == refIdx));
            final List<List<GATKRead>> ev = new ArrayList<>();
            final List<IdentityHashMap<GATKRead, Integer>> index = new ArrayList<>();
            final double[][][] vals = new double[nSamples][][];
            out.println("CASE " + c + " " + nSamples + " " + nAlleles + " " + refIdx);
            final int sizeClass = rnd.nextInt(6);
            for (int s = 0; s < nSamples; s++) {
                final int n = sizeClass == 0 ? rnd.nextInt(3) : sizeClass == 5 ? 100 + rnd.nextInt(BIG) : 1 + rnd.nextInt(60);
                final List<GATKRead> l = new ArrayList<>();
                final IdentityHashMap<GATKRead, Integer> idx = new IdentityHashMap<>();
                // pool of names: real names, with repeats (pairs, sometimes triples and more)
                final List<String> pool = new ArrayList<>();
                final int nameMode = rnd.nextInt(4);
                while (pool.size() < n) {
                    final String nm = nameMode == 3 ? ("r" + rnd.nextInt(40)) : nameMode == 2 ? collidingName() : names.get(rnd.nextInt(names.size()));
                    final int reps = nameMode == 3 ? 1 : (rnd.nextInt(10) < 6 ? 2 : rnd.nextInt(10) < 8 ? 1 : 3 + rnd.nextInt(2));
                    for (int k = 0; k < reps && pool.size() < n; k++) pool.add(nm);
                }
                Collections.shuffle(pool, rnd);
                out.println("E " + n);
                final Set<String> seen = new HashSet<>();
                for (int i = 0; i < n; i++) {
                    int start, len, flags;
                    String key;
                    do {
                        start = 1000 + rnd.nextInt(300);
                        len = 20 + rnd.nextInt(80);
                        flags = 1 | (rnd.nextBoolean() ? 0x40 : 0x80) | (rnd.nextBoolean() ? 0x10 : 0) | (rnd.nextInt(6) == 0 ? 0x400 : 0) | (rnd.nextInt(8) == 0 ? 0x800 : 0) | (rnd.nextInt(10) == 0 ? 0x100 : 0);
                        key = pool.get(i) + ":" + start + ":" + len + ":" + flags;
                    } while (!seen.add(key));
                    final GATKRead r = ArtificialReadUtils.createArtificialRead(header, pool.get(i), 0, start, len);
                    ((SAMRecordToGATKReadAdapter) r).getEncapsulatedSamRecord().setFlags(flags);
                    l.add(r);
                    idx.put(r, i);
                    out.println("R " + pool.get(i) + " " + flags + " " + start + " " + len);
                }
                ev.add(l);
                index.add(idx);
                vals[s] = new double[nAlleles][n];
                for (int a = 0; a < nAlleles; a++) for (int r = 0; r < n; r++) vals[s][a][r] = randomValue(mode);
            }
            dumpMatrix(make(samples, alleles, ev, vals));

            // normalizeLikelihoods
            for (final boolean sym : new boolean[]{true, false}) {
                final double cap = rnd.nextBoolean() ? -4.5 : -rnd.nextDouble() * 3 - 0.01;
                final AlleleLikelihoods<GATKRead, Allele> lk = make(samples, alleles, ev, vals);
                lk.normalizeLikelihoods(cap, sym);
                out.println("NORM " + hex(cap) + " " + (sym ? 1 : 0));
                dumpMatrix(lk);
            }
            // bestAllelesBreakingTies
            for (int variant = 0; variant < 4; variant++) {
                final AlleleLikelihoods<GATKRead, Allele> lk = make(samples, alleles, ev, vals);
                final boolean natural = (variant & 1) == 1;
                if (natural) lk.switchToNaturalLog();
                final boolean custom = variant >= 2;
                final double[] prio = new double[nAlleles];
                for (int a = 0; a < nAlleles; a++) prio[a] = rnd.nextInt(4) - 1;
                final StringBuilder sb = new StringBuilder("BEST " + (natural ? 1 : 0) + " " + (custom ? 1 : 0));
                for (double p : prio) sb.append(' ').append(hex(p));
                out.println(sb);
                final Function<Allele, Double> f = a -> prio[alleles.indexOf(a)];
                final Collection<AlleleLikelihoods<GATKRead, Allele>.BestAllele> best = custom ? lk.bestAllelesBreakingTies(f) : lk.bestAllelesBreakingTies();
                for (final AlleleLikelihoods<GATKRead, Allele>.BestAllele b : best) {
                    final int s = samples.indexOf(b.sample);
                    out.println("B " + s + " " + index.get(s).get(b.evidence) + " " + (b.allele == null ? -1 : alleles.indexOf(b.allele)) + " "
                            + (b.second_best_allele == null ? -1 : alleles.indexOf(b.second_best_allele)) + " " + hex(b.likelihood) + " " + hex(b.secondBestLikelihood) + " " + hex(b.confidence) + " " + (b.isInformative() ? 1 : 0));
                }
                out.println("BEND");
                if (natural) dumpMatrix(lk);
            }
            // marginalize
            {
                final AlleleLikelihoods<GATKRead, Allele> lk = make(samples, alleles, ev, vals);
                final int nNew = 1 + rnd.nextInt(4);
                final Map<Allele, List<Allele>> map = new LinkedHashMap<>();
                final int newRef = rnd.nextInt(nNew + 1);
                final StringBuilder sb = new StringBuilder("MARG " + nNew);
                for (int b = 0; b < nNew; b++) {
                    final List<Allele> olds = new ArrayList<>();
                    final int k = rnd.nextInt(10) == 0 ? 0 : 1 + rnd.nextInt(nAlleles);
                    sb.append(' ').append(b == newRef ? 1 : 0).append(' ').append(k);
                    for (int j = 0; j < k; j++) { final int o = rnd.nextInt(nAlleles); olds.add(alleles.get(o)); sb.append(' ').append(o); }
                    map.put(Allele.create("C" + alleleBases(b), b == newRef), olds);
                }
                out.println(sb);
                final AlleleLikelihoods<GATKRead, Allele> m = lk.marginalize(map);
                dumpMatrix(m);
                // best alleles on the marginalized object exercise the new reference index
                for (final AlleleLikelihoods<GATKRead, Allele>.BestAllele b : m.bestAllelesBreakingTies()) {
                    out.println("B " + samples.indexOf(b.sample) + " " + index.get(samples.indexOf(b.sample)).get(b.evidence) + " " + (b.allele == null ? -1 : m.indexOfAllele(b.allele)) + " "
                            + (b.second_best_allele == null ? -1 : m.indexOfAllele(b.second_best_allele)) + " " + hex(b.likelihood) + " " + hex(b.secondBestLikelihood) + " " + hex(b.confidence) + " " + (b.isInformative() ? 1 : 0));
                }
                out.println("BEND");
            }
            // groupEvidence by read name into fragments
            {
                final AlleleLikelihoods<GATKRead, Allele> lk = make(samples, alleles, ev, vals);
                if (rnd.nextBoolean()) lk.switchToNaturalLog();
                final AlleleLikelihoods<Fragment, Allele> g = lk.groupEvidence(GATKRead::getName, Fragment::createAndAvoidFailure);
                out.println("GROUP " + (g.isNaturalLog() ? 1 : 0));
                for (int s = 0; s < nSamples; s++) {
                    out.println("G " + g.sampleEvidenceCount(s));
                    for (final Fragment f : g.sampleEvidence(s)) {
                        final StringBuilder sb = new StringBuilder("F " + f.getStart() + " " + f.getEnd());
                        for (final GATKRead r : f.getReads()) sb.append(' ').append(index.get(s).get(r));
                        out.println(sb);
                    }
                }
                dumpMatrix(g);
                // retain on fragments by overlap
                final SimpleInterval iv = new SimpleInterval("1", 1100, 1150);
                g.retainEvidence(iv::overlaps);
                out.println("GRETAIN");
                for (int s = 0; s < nSamples; s++) {
                    final StringBuilder sb = new StringBuilder("G");
                    for (final Fragment f : g.sampleEvidence(s)) sb.append(' ').append(index.get(s).get(f.getReads().get(0)));
                    out.println(sb);
                }
                dumpMatrix(g);
            }
            // filterPoorlyModeledEvidence + retainEvidence + marginalize (filtered evidence is carried over)
            {
                final AlleleLikelihoods<GATKRead, Allele> lk = make(samples, alleles, ev, vals);
                final double scale = rnd.nextDouble() * 2;
                out.println("FILTER " + hex(scale));
                lk.filterPoorlyModeledEvidence(r -> -scale * (r.getStart() % 7));
                dumpEvidence("K", lk, index, false);
                dumpEvidence("X", lk, index, true);
                dumpMatrix(lk);
                lk.retainEvidence(r -> r.getStart() % 3 != 0);
                out.println("RETAIN");
                dumpEvidence("K", lk, index, false);
                dumpEvidence("X", lk, index, true);
                dumpMatrix(lk);
            }
        }
        out.println("DONE");
        out.close();
    }
}

// Fixture generator for the m2-math differential tests.
// Run (from crates/m2-math):
//   java -cp /home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar tests/java/Gen.java tests/data
// Every expected value below is produced by the real GATK 4.6.1.0 / commons-math3 / GKL code.
import java.io.*;
import java.lang.reflect.*;
import java.util.*;
import java.util.stream.*;
import org.apache.commons.math3.linear.*;
import org.apache.commons.math3.special.Gamma;
import org.apache.commons.math3.util.CombinatoricsUtils;
import org.apache.commons.math3.util.FastMath;
import org.broadinstitute.gatk.nativebindings.pairhmm.*;
import org.broadinstitute.gatk.nativebindings.smithwaterman.*;
import org.broadinstitute.hellbender.tools.walkers.mutect.*;
import org.broadinstitute.hellbender.tools.walkers.readorientation.BetaDistributionShape;
import org.broadinstitute.hellbender.utils.*;
import org.broadinstitute.hellbender.utils.pairhmm.*;
import org.broadinstitute.hellbender.utils.smithwaterman.*;

public class Gen {
    static String d(double x) { return Double.toString(x); }
    static String da(double[] a) { return a.length == 0 ? "-" : Arrays.stream(a).mapToObj(Gen::d).collect(Collectors.joining(",")); }
    static String ia(int[] a) { return a.length == 0 ? "-" : Arrays.stream(a).mapToObj(Integer::toString).collect(Collectors.joining(",")); }
    static PrintWriter open(String dir, String name) throws IOException { return new PrintWriter(new BufferedWriter(new FileWriter(new File(dir, name)))); }

    public static void main(String[] args) throws Exception {
        String dir = args[0];
        Set<String> what = new HashSet<>(Arrays.asList(args).subList(1, args.length));
        if (what.isEmpty() || what.contains("random")) random(dir);
        if (what.isEmpty() || what.contains("gamma")) gamma(dir);
        if (what.isEmpty() || what.contains("math")) math(dir);
        if (what.isEmpty() || what.contains("somatic")) somatic(dir);
        if (what.isEmpty() || what.contains("sw")) sw(dir);
        if (what.isEmpty() || what.contains("hmm")) hmm(dir);
        if (what.contains("hmmbig")) hmmBig(dir);   // optional, large: only used to study GKL rounding behaviour
    }

    // ---------------------------------------------------------------- java.util.Random
    static void random(String dir) throws Exception {
        try (PrintWriter w = open(dir, "random.txt")) {
            long[] seeds = {47382911L, 0L, 1L, -1L, 42L, 0x5DEECE66DL, Long.MAX_VALUE, Long.MIN_VALUE, 123456789012345L};
            for (long seed : seeds) {
                Random r = new Random(seed);
                StringBuilder sb = new StringBuilder("seed\t" + seed);
                for (int i = 0; i < 20; i++) sb.append("\ti:").append(r.nextInt());
                for (int b : new int[]{1, 2, 3, 7, 10, 16, 100, 1000, 1 << 20, (1 << 30) + 1, Integer.MAX_VALUE, 3, 6, 1 << 30})
                    for (int i = 0; i < 4; i++) sb.append("\tb").append(b).append(":").append(r.nextInt(b));
                for (int i = 0; i < 10; i++) sb.append("\td:").append(d(r.nextDouble()));
                for (int i = 0; i < 10; i++) sb.append("\tl:").append(r.nextLong());
                for (int i = 0; i < 10; i++) sb.append("\tz:").append(r.nextBoolean() ? 1 : 0);
                for (int i = 0; i < 9; i++) sb.append("\tg:").append(d(r.nextGaussian()));
                for (int i = 0; i < 5; i++) sb.append("\tf:").append(Float.toString(r.nextFloat()));
                for (int i = 0; i < 5; i++) sb.append("\ti:").append(r.nextInt());
                w.println(sb);
            }
            // GATK global generator: fresh, then after reset
            Random g = Utils.getRandomGenerator();
            Utils.resetRandomGenerator();
            StringBuilder sb = new StringBuilder("gatk");
            for (int i = 0; i < 10; i++) sb.append("\ti:").append(g.nextInt());
            for (int i = 0; i < 10; i++) sb.append("\tb100:").append(g.nextInt(100));
            for (int i = 0; i < 10; i++) sb.append("\td:").append(d(g.nextDouble()));
            w.println(sb);
            Utils.resetRandomGenerator();
            sb = new StringBuilder("gatk");
            for (int i = 0; i < 10; i++) sb.append("\ti:").append(g.nextInt());
            w.println(sb);
        }
    }

    // ---------------------------------------------------------------- digamma / logGamma grids
    static void gamma(String dir) throws Exception {
        Random r = new Random(1);
        try (PrintWriter w = open(dir, "gamma.txt")) {
            List<Double> xs = new ArrayList<>();
            for (int e = -300; e <= 300; e += 7) xs.add(Math.pow(10, e) * (1 + r.nextDouble()));
            for (int e = -12; e <= 12; e++) for (int k = 0; k < 12; k++) xs.add(Math.pow(10, e) * (1 + 9 * r.nextDouble()));
            for (int k = 0; k < 1500; k++) xs.add(r.nextDouble() * 10);
            for (int k = 0; k < 1500; k++) xs.add(r.nextDouble() * 60);
            for (int k = 0; k < 500; k++) xs.add(r.nextDouble() * 3000);
            for (int k = 1; k <= 300; k++) xs.add((double) k);
            for (int k = 1; k <= 300; k++) xs.add(k / 2.0);
            for (int k = 1; k <= 60; k++) xs.add(k * 1000.0);
            for (double x : new double[]{0.5, 1.5, 2.5, 8.0, 49.0, 1e-5, Math.nextUp(0.5), Math.nextDown(0.5), Math.nextUp(2.5), Math.nextDown(2.5),
                    Math.nextUp(8.0), Math.nextDown(8.0), Math.nextUp(49.0), Math.nextDown(49.0), Math.nextUp(1e-5), Math.nextDown(1e-5), Math.nextUp(1.5), Math.nextDown(1.5),
                    Math.nextUp(1.0), Math.nextDown(1.0), Math.nextUp(2.0), Math.nextDown(2.0), 3.5, 4.5, 5.5, 6.5, 7.5, Double.MIN_VALUE, Double.MAX_VALUE / 4})
                xs.add(x);
            for (double x : xs) w.println(d(x) + "\t" + d(Gamma.digamma(x)) + "\t" + d(Gamma.logGamma(x)));
            // special values
            for (double x : new double[]{0.0, -1.0, -0.5, -2.5, Double.NaN, Double.POSITIVE_INFINITY})
                w.println(d(x) + "\t" + (x <= 0 || Double.isNaN(x) || Double.isInfinite(x) ? "skip" : d(Gamma.digamma(x))) + "\t" + d(Gamma.logGamma(x)));
        }
    }

    // ---------------------------------------------------------------- MathUtils & friends
    static double[] rvec(Random r, int n, double lo, double hi, double pNegInf) {
        double[] a = new double[n];
        for (int i = 0; i < n; i++) a[i] = r.nextDouble() < pNegInf ? Double.NEGATIVE_INFINITY : lo + (hi - lo) * r.nextDouble();
        return a;
    }
    static void line(PrintWriter w, String fn, String args, String res) { w.println(fn + "\t" + args + "\t" + res); }

    static void math(String dir) throws Exception {
        Random r = new Random(2);
        try (PrintWriter w = open(dir, "math.txt")) {
            // constants
            {
                Field f1 = QualityUtils.class.getDeclaredField("MIN_LOG10_SCALED_QUAL"); f1.setAccessible(true);
                Field f2 = Class.forName("org.broadinstitute.hellbender.utils.pairhmm.LoglessPairHMM").getDeclaredField("INITIAL_CONDITION_LOG10"); f2.setAccessible(true);
                Field f3 = Gamma.class.getDeclaredField("HALF_LOG_2_PI"); f3.setAccessible(true);
                line(w, "const", "LOG10_ONE_HALF", d(MathUtils.LOG10_ONE_HALF));
                line(w, "const", "LOG10_ONE_THIRD", d(MathUtils.LOG10_ONE_THIRD));
                line(w, "const", "LOG_ONE_THIRD", d(MathUtils.LOG_ONE_THIRD));
                line(w, "const", "LOG_2", d(MathUtils.LOG_2));
                line(w, "const", "INV_LOG_2", d(MathUtils.INV_LOG_2));
                line(w, "const", "LOG_10", d(MathUtils.LOG_10));
                line(w, "const", "INV_LOG_10", d(MathUtils.INV_LOG_10));
                line(w, "const", "LOG10_E", d(MathUtils.LOG10_E));
                line(w, "const", "LOG_ONE_HALF", d(NaturalLogUtils.LOG_ONE_HALF));
                line(w, "const", "PHRED_TO_LOG_PROB_MULTIPLIER", d(QualityUtils.PHRED_TO_LOG_PROB_MULTIPLIER));
                line(w, "const", "LOG_PROB_TO_PHRED_MULTIPLIER", d(QualityUtils.LOG_PROB_TO_PHRED_MULTIPLIER));
                line(w, "const", "MIN_LOG10_SCALED_QUAL", d(f1.getDouble(null)));
                line(w, "const", "INITIAL_CONDITION_LOG10", d(f2.getDouble(null)));
                line(w, "const", "HALF_LOG_2_PI", d(f3.getDouble(null)));
            }
            for (int it = 0; it < 400; it++) {
                int n = 1 + r.nextInt(8);
                double scale = new double[]{0.001, 0.1, 3, 20, 400}[r.nextInt(5)];
                double[] a = rvec(r, n, -scale, 0, it % 7 == 0 ? 0.3 : 0.0);
                if (it % 11 == 0 && n > 1) a[r.nextInt(n)] = a[r.nextInt(n)]; // ties
                if (it % 13 == 0) Arrays.fill(a, Double.NEGATIVE_INFINITY);
                line(w, "log10SumLog10", da(a), d(MathUtils.log10SumLog10(a.clone())));
                line(w, "log10sumLog10", da(a), d(MathUtils.log10sumLog10(a.clone())));
                line(w, "approximateLog10SumLog10", da(a), d(MathUtils.approximateLog10SumLog10(a.clone())));
                line(w, "logSumExp", da(a), d(NaturalLogUtils.logSumExp(a.clone())));
                line(w, "maxElementIndex", da(a), Integer.toString(MathUtils.maxElementIndex(a)));
                line(w, "sum", da(a), d(MathUtils.sum(a)));
                if (it % 13 != 0) {
                    line(w, "normalizeLog10", da(a), da(MathUtils.normalizeLog10(a.clone())));
                    line(w, "normalizeFromLog10ToLinearSpace", da(a), da(MathUtils.normalizeFromLog10ToLinearSpace(a.clone())));
                    line(w, "normalizeLog", da(a), da(NaturalLogUtils.normalizeLog(a.clone())));
                    line(w, "normalizeFromLogToLinearSpace", da(a), da(NaturalLogUtils.normalizeFromLogToLinearSpace(a.clone())));
                    line(w, "scaleLogSpaceArrayForNumericalStability", da(a), da(MathUtils.scaleLogSpaceArrayForNumericalStability(a.clone())));
                }
                if (n >= 2) {
                    line(w, "log10SumLog10_2", d(a[0]) + "," + d(a[1]), d(MathUtils.log10SumLog10(a[0], a[1])));
                    line(w, "approximateLog10SumLog10_2", d(a[0]) + "," + d(a[1]), d(MathUtils.approximateLog10SumLog10(a[0], a[1])));
                    line(w, "logSumLog", d(a[0]) + "," + d(a[1]), d(NaturalLogUtils.logSumLog(a[0], a[1])));
                    double[] p = {-a[0] * 10, -a[1] * 10};
                    if (!Double.isInfinite(p[0]) && !Double.isInfinite(p[1])) line(w, "phredSum", da(p), d(QualityUtils.phredSum(p)));
                }
                if (n >= 3) {
                    line(w, "log10SumLog10_3", d(a[0]) + "," + d(a[1]) + "," + d(a[2]), d(MathUtils.log10SumLog10(a[0], a[1], a[2])));
                    line(w, "approximateLog10SumLog10_3", d(a[0]) + "," + d(a[1]) + "," + d(a[2]), d(MathUtils.approximateLog10SumLog10(a[0], a[1], a[2])));
                    int from = r.nextInt(n), to = from + r.nextInt(n - from + 1);
                    line(w, "approximateLog10SumLog10_range", from + "," + to + "," + da(a), d(MathUtils.approximateLog10SumLog10(a, from, to)));
                    line(w, "log10SumLog10_range", from + "," + to + "," + da(a), d(MathUtils.log10SumLog10(a, from, to)));
                }
                if (it % 13 != 0 && it % 7 != 0) {
                    double[] p = MathUtils.applyToArray(a, x -> -10 * x);
                    line(w, "phredSum", da(p), d(QualityUtils.phredSum(p)));
                }
                double[] pos = rvec(r, n, 0, scale, 0);
                line(w, "normalizeSumToOne", da(pos), da(MathUtils.normalizeSumToOne(pos)));
                Dirichlet dir0 = new Dirichlet(pos);
                line(w, "effectiveMultinomialWeights", da(pos), da(dir0.effectiveMultinomialWeights()));
                line(w, "effectiveLog10MultinomialWeights", da(pos), da(dir0.effectiveLog10MultinomialWeights()));
                line(w, "effectiveLogMultinomialWeights", da(pos), da(dir0.effectiveLogMultinomialWeights()));
                line(w, "meanWeights", da(pos), da(dir0.meanWeights()));
                line(w, "log10MeanWeights", da(pos), da(dir0.log10MeanWeights()));
                line(w, "logDirichletNormalization", da(pos), d(SomaticLikelihoodsEngine.logDirichletNormalization(pos)));
                int[] counts = new int[n];
                for (int i = 0; i < n; i++) counts[i] = r.nextInt(50);
                line(w, "dirichletMultinomial", da(pos) + ";" + ia(counts), d(MathUtils.dirichletMultinomial(pos, counts)));
                // medians
                int[] iv = new int[n + r.nextInt(4)];
                for (int i = 0; i < iv.length; i++) iv[i] = r.nextInt(120) - (it % 3 == 0 ? 60 : 0);
                line(w, "median_int", ia(iv), Integer.toString(MathUtils.median(iv)));
                List<Integer> il = Arrays.stream(iv).boxed().collect(Collectors.toList());
                line(w, "median_collection", ia(iv), d(MathUtils.median(il)));
                line(w, "arrayMax_int", ia(iv), Integer.toString(MathUtils.arrayMax(iv)));
                line(w, "arrayMin_int", ia(iv), Integer.toString(MathUtils.arrayMin(iv)));
                line(w, "maxElementIndex_int", ia(iv), Integer.toString(MathUtils.maxElementIndex(iv)));
                line(w, "minElementIndex_int", ia(iv), Integer.toString(MathUtils.minElementIndex(iv)));
                line(w, "secondSmallestMinusSmallest", ia(iv), Integer.toString(MathUtils.secondSmallestMinusSmallest(iv, -7)));
                line(w, "normalizePLs", ia(iv), ia(MathUtils.normalizePLs(iv)));
            }
            for (int it = 0; it < 600; it++) {
                double x = -Math.pow(10, -8 + 11 * r.nextDouble());
                line(w, "log1mexp", d(x), d(NaturalLogUtils.log1mexp(x)));
                line(w, "log10OneMinusPow10", d(x), d(MathUtils.log10OneMinusPow10(x)));
                double p = it < 300 ? r.nextDouble() : Math.pow(10, -30 * r.nextDouble());
                line(w, "log10OneMinusX", d(p), d(MathUtils.log10OneMinusX(p)));
                line(w, "errorProbToQual", d(p), Integer.toString(QualityUtils.errorProbToQual(p) & 0xff));
                line(w, "errorProbToQual_max", d(p) + ",40", Integer.toString(QualityUtils.errorProbToQual(p, (byte) 40) & 0xff));
                line(w, "errorProbToQual_max", d(p) + ",200", Integer.toString(QualityUtils.errorProbToQual(p, 200) & 0xff));
                line(w, "trueProbToQual", d(p), Integer.toString(QualityUtils.trueProbToQual(p) & 0xff));
                line(w, "trueProbToQual", d(1 - p), Integer.toString(QualityUtils.trueProbToQual(1 - p) & 0xff));
                line(w, "phredScaleErrorRate", d(p), d(QualityUtils.phredScaleErrorRate(p)));
                line(w, "phredScaleCorrectRate", d(p), d(QualityUtils.phredScaleCorrectRate(p)));
                line(w, "phredScaleLog10ErrorRate", d(x), d(QualityUtils.phredScaleLog10ErrorRate(x)));
                line(w, "phredScaleLog10CorrectRate", d(x), d(QualityUtils.phredScaleLog10CorrectRate(x)));
                line(w, "fastBernoulliEntropy", d(p), d(MathUtils.fastBernoulliEntropy(p)));
                double v = (r.nextDouble() - 0.5) * Math.pow(10, r.nextInt(6));
                int nd = 1 + r.nextInt(5);
                line(w, "roundToNDecimalPlaces", d(v) + "," + nd, d(MathUtils.roundToNDecimalPlaces(v, nd)));
                line(w, "fastRound", d(v), Integer.toString(MathUtils.fastRound(v)));
                line(w, "log10Gamma", d(Math.abs(v) + 1e-3), d(MathUtils.log10Gamma(Math.abs(v) + 1e-3)));
                line(w, "log10ToLog", d(v), d(MathUtils.log10ToLog(v)));
                line(w, "logToLog10", d(v), d(MathUtils.logToLog10(v)));
                line(w, "logProbToPhred", d(x), d(QualityUtils.logProbToPhred(x)));
            }
            for (double p : new double[]{0.0, 1.0, 0.5, 1e-300, Double.MIN_VALUE, 0.1, 0.01, 0.001, Math.pow(10, -0.05), Math.pow(10, -0.15), Math.pow(10, -9.35), Math.pow(10, -9.45)}) {
                line(w, "errorProbToQual", d(p), Integer.toString(QualityUtils.errorProbToQual(p) & 0xff));
                line(w, "trueProbToQual", d(p), Integer.toString(QualityUtils.trueProbToQual(p) & 0xff));
                line(w, "phredScaleErrorRate", d(p), d(QualityUtils.phredScaleErrorRate(p)));
                line(w, "phredScaleCorrectRate", d(p), d(QualityUtils.phredScaleCorrectRate(p)));
                line(w, "log10OneMinusX", d(p), d(MathUtils.log10OneMinusX(p)));
            }
            for (int q = 0; q <= 254; q++) {
                byte b = (byte) q;
                line(w, "qual", Integer.toString(q), d(QualityUtils.qualToErrorProb(b)) + "," + d(QualityUtils.qualToProb(b)) + "," + d(QualityUtils.qualToProbLog10(b)) + ","
                        + d(QualityUtils.qualToErrorProbLog10(b)) + "," + d(NaturalLogUtils.qualToLogErrorProb(b)) + "," + d(NaturalLogUtils.qualToLogProb(b)) + ","
                        + d(QualityUtils.qualToErrorProb(q + 0.37)) + "," + d(QualityUtils.qualToProb(q + 0.37)));
            }
            for (int q = -300; q <= 300; q += 3) line(w, "boundQual", Integer.toString(q), (QualityUtils.boundQual(q) & 0xff) + "," + (QualityUtils.boundQual(q, (byte) 200) & 0xff));
            for (int i = 0; i <= 2000; i++) line(w, "digamma_int", Integer.toString(i == 0 ? 1 : i * (i < 300 ? 1 : 97)), d(MathUtils.digamma(i == 0 ? 1 : i * (i < 300 ? 1 : 97))));
            for (int n = 0; n <= 80; n++) line(w, "factorialLog", Integer.toString(n), d(CombinatoricsUtils.factorialLog(n)));
            for (int n : new int[]{200, 1029, 1030, 5000}) line(w, "factorialLog", Integer.toString(n), d(CombinatoricsUtils.factorialLog(n)));
            for (int n = 0; n <= 70; n++) for (int k = 0; k <= n; k++) line(w, "binomialCoefficientLog", n + "," + k, d(CombinatoricsUtils.binomialCoefficientLog(n, k)));
            for (int it = 0; it < 600; it++) {
                int n = 67 + r.nextInt(it < 400 ? 1100 : 20000);
                int k = r.nextInt(n + 1);
                line(w, "binomialCoefficientLog", n + "," + k, d(CombinatoricsUtils.binomialCoefficientLog(n, k)));
            }
            for (int i = 0; i <= 127; i++) for (int j = 0; j <= 127; j += (i <= 60 ? 1 : 5))
                line(w, "matchToMatchProb", i + "," + j, d(PairHMMModel.matchToMatchProb(i, j)) + "," + d(PairHMMModel.matchToMatchProbLog10(i, j)));
            for (int i : new int[]{200, 254, 255, 300}) for (int j : new int[]{0, 10, 45, 254, 255, 280})
                line(w, "matchToMatchProb", i + "," + j, d(PairHMMModel.matchToMatchProb(i, j)) + "," + d(PairHMMModel.matchToMatchProbLog10(i, j)));
            for (int it = 0; it < 200; it++) {
                byte i = (byte) r.nextInt(94), dq = (byte) r.nextInt(94), g = (byte) r.nextInt(94);
                line(w, "qualToTransProbs", i + "," + dq + "," + g, da(PairHMMModel.qualToTransProbs(i, dq, g)) + "," + da(PairHMMModel.qualToTransProbsLog10(i, dq, g)));
            }
            // Mutect2Engine.logLikelihoodRatio
            for (int it = 0; it < 500; it++) {
                int nRef = r.nextInt(it < 250 ? 60 : 3000);
                int nAlt = r.nextInt(it < 250 ? 12 : 200);
                List<Byte> quals = new ArrayList<>();
                int[] qi = new int[nAlt];
                for (int i = 0; i < nAlt; i++) { qi[i] = r.nextInt(60); quals.add((byte) qi[i]); }
                int rep = 1 + r.nextInt(4);
                double alpha = 0.01 + 5 * r.nextDouble(), beta = 0.01 + 50 * r.nextDouble();
                line(w, "logLikelihoodRatio", nRef + ";" + ia(qi) + ";" + rep + ";" + d(alpha) + "," + d(beta),
                        d(Mutect2Engine.logLikelihoodRatio(nRef, quals)) + "," + d(Mutect2Engine.logLikelihoodRatio(nRef, quals, rep)) + ","
                                + d(Mutect2Engine.logLikelihoodRatio(nRef, quals, rep, Optional.of(new BetaDistributionShape(alpha, beta)))));
                double ep = Math.pow(10, -6 * r.nextDouble());
                line(w, "logLikelihoodRatio_const", nRef + "," + nAlt + "," + d(ep), d(Mutect2Engine.logLikelihoodRatio(nRef, nAlt, ep)));
            }
            // FastMath vs Math deviation probes (informational: used to justify using libm in the port)
            long maxUlpLog = 0, maxUlpExp = 0, maxUlpLog1p = 0;
            for (int it = 0; it < 2000000; it++) {
                double x = Math.pow(10, -20 + 40 * r.nextDouble());
                maxUlpLog = Math.max(maxUlpLog, Math.abs(Double.doubleToLongBits(FastMath.log(x)) - Double.doubleToLongBits(Math.log(x))));
                double y = -700 + 1400 * r.nextDouble();
                maxUlpExp = Math.max(maxUlpExp, Math.abs(Double.doubleToLongBits(FastMath.exp(y)) - Double.doubleToLongBits(Math.exp(y))));
                double z = -0.5 + r.nextDouble();
                maxUlpLog1p = Math.max(maxUlpLog1p, Math.abs(Double.doubleToLongBits(FastMath.log1p(z)) - Double.doubleToLongBits(Math.log1p(z))));
            }
            System.err.println("max ulp diff FastMath vs Math: log=" + maxUlpLog + " exp=" + maxUlpExp + " log1p=" + maxUlpLog1p);
        }
    }

    // ---------------------------------------------------------------- SomaticLikelihoodsEngine
    static void somatic(String dir) throws Exception {
        Random r = new Random(3);
        Method gec = SomaticLikelihoodsEngine.class.getDeclaredMethod("getEffectiveCounts", RealMatrix.class, double[].class, double[].class);
        gec.setAccessible(true);
        try (PrintWriter w = open(dir, "somatic.txt")) {
            for (int it = 0; it < 300; it++) {
                int nA = 1 + r.nextInt(6), nR = 1 + r.nextInt(it < 250 ? 60 : 600);
                double[][] m = new double[nA][nR];
                double spread = new double[]{0.5, 5, 40, 300}[r.nextInt(4)];
                for (int a = 0; a < nA; a++) for (int k = 0; k < nR; k++) m[a][k] = -spread * r.nextDouble() * (r.nextInt(3) == 0 ? 1 : 0.1) + (it % 17 == 0 && r.nextInt(20) == 0 ? Double.NEGATIVE_INFINITY : 0);
                // make sure no read is -inf for all alleles
                for (int k = 0; k < nR; k++) if (Double.isInfinite(m[0][k])) m[0][k] = -1.0;
                RealMatrix mat = new Array2DRowRealMatrix(m);
                double[] prior = new double[nA];
                for (int a = 0; a < nA; a++) prior[a] = it % 5 == 0 ? 1.0 : 0.01 + 3 * r.nextDouble();
                double[] weights = new double[nR];
                for (int k = 0; k < nR; k++) weights[k] = r.nextDouble();
                StringBuilder sb = new StringBuilder();
                sb.append(nA).append('\t').append(nR).append('\t');
                sb.append(Arrays.stream(m).map(Gen::da).collect(Collectors.joining(";"))).append('\t');
                sb.append(da(prior)).append('\t').append(da(weights)).append('\t');
                sb.append(da(SomaticLikelihoodsEngine.alleleFractionsPosterior(mat, prior))).append('\t');
                sb.append(da(SomaticLikelihoodsEngine.alleleFractionsPosterior(mat, prior, weights))).append('\t');
                sb.append(da((double[]) gec.invoke(null, mat, prior, null))).append('\t');
                sb.append(da((double[]) gec.invoke(null, mat, prior, weights))).append('\t');
                sb.append(d(SomaticLikelihoodsEngine.logEvidence(mat, prior)));
                w.println(sb);
            }
        }
    }

    // ---------------------------------------------------------------- sequence helpers
    static final byte[] BASES = {'A', 'C', 'G', 'T'};
    static byte[] randSeq(Random r, int n) { byte[] b = new byte[n]; for (int i = 0; i < n; i++) b[i] = BASES[r.nextInt(4)]; return b; }
    static byte[] repeatSeq(Random r, int n) {
        ByteArrayOutputStream o = new ByteArrayOutputStream();
        while (o.size() < n) {
            int mode = r.nextInt(3);
            if (mode == 0) { byte[] u = randSeq(r, 1 + r.nextInt(6)); int rep = 2 + r.nextInt(15); for (int i = 0; i < rep; i++) o.write(u, 0, u.length); }
            else if (mode == 1) { byte b = BASES[r.nextInt(4)]; int rep = 3 + r.nextInt(20); for (int i = 0; i < rep; i++) o.write(b); }
            else { byte[] u = randSeq(r, 1 + r.nextInt(12)); o.write(u, 0, u.length); }
        }
        return Arrays.copyOf(o.toByteArray(), n);
    }
    static byte[] mutate(Random r, byte[] s, double pSub, double pIns, double pDel, int maxIndel) {
        ByteArrayOutputStream o = new ByteArrayOutputStream();
        for (int i = 0; i < s.length; i++) {
            double u = r.nextDouble();
            if (u < pSub) o.write(BASES[r.nextInt(4)]);
            else if (u < pSub + pIns) { int l = 1 + r.nextInt(maxIndel); if (r.nextBoolean()) { for (int k = 0; k < l; k++) o.write(s[Math.max(0, i - k)]); } else { byte[] x = randSeq(r, l); o.write(x, 0, l); } o.write(s[i]); }
            else if (u < pSub + pIns + pDel) { i += r.nextInt(maxIndel); }
            else o.write(s[i]);
        }
        byte[] out = o.toByteArray();
        return out.length == 0 ? new byte[]{s[0]} : out;
    }
    static byte[] sub(Random r, byte[] s, int minLen) {
        if (s.length <= minLen) return s.clone();
        int len = minLen + r.nextInt(s.length - minLen + 1);
        int st = r.nextInt(s.length - len + 1);
        return Arrays.copyOfRange(s, st, st + len);
    }

    // ---------------------------------------------------------------- Smith-Waterman
    static void sw(String dir) throws Exception {
        Random r = new Random(4);
        SWParameters[] params = {SmithWatermanAlignmentConstants.ORIGINAL_DEFAULT, SmithWatermanAlignmentConstants.STANDARD_NGS,
                SmithWatermanAlignmentConstants.NEW_SW_PARAMETERS, SmithWatermanAlignmentConstants.ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS,
                new SWParameters(1, -1, -1, -1), new SWParameters(5, -4, -2, -2)};
        SmithWatermanAligner java = SmithWatermanJavaAligner.getInstance();
        SmithWatermanAligner nat = null;
        try { nat = new SmithWatermanIntelAligner(); } catch (Throwable t) { System.err.println("native SW unavailable: " + t); }
        int nCases = 0, nNatDiff = 0;
        try (PrintWriter w = open(dir, "sw.txt")) {
            for (int it = 0; it < 900; it++) {
                int kind = it % 9;
                int refLen = 1 + r.nextInt(kind == 8 ? 12 : (it % 50 == 0 ? 900 : 320));
                byte[] ref = (kind == 3 || kind == 4) ? repeatSeq(r, refLen) : randSeq(r, refLen);
                byte[] alt;
                switch (kind) {
                    case 0: alt = mutate(r, ref, 0.02, 0.01, 0.01, 8); break;                       // near-identical full length
                    case 1: alt = mutate(r, sub(r, ref, 1), 0.03, 0.02, 0.02, 12); break;           // read-like substring
                    case 2: alt = randSeq(r, 1 + r.nextInt(200)); break;                            // unrelated
                    case 3: alt = mutate(r, ref, 0.01, 0.04, 0.04, 20); break;                      // repeats, indel rich
                    case 4: alt = mutate(r, sub(r, ref, 1), 0.0, 0.05, 0.05, 30); break;            // repeats, substring
                    case 5: { byte[] x = mutate(r, ref, 0.05, 0.03, 0.03, 40); byte[] pre = randSeq(r, r.nextInt(30)); byte[] post = randSeq(r, r.nextInt(30)); // overhangs
                        ByteArrayOutputStream o = new ByteArrayOutputStream(); o.write(pre); o.write(x); o.write(post); alt = o.toByteArray(); break; }
                    case 6: alt = sub(r, ref, 1); break;                                            // exact substring
                    case 7: { byte[] x = sub(r, ref, Math.min(ref.length, 5)); int cut = x.length / 2; int del = r.nextInt(60); // one big deletion / insertion
                        ByteArrayOutputStream o = new ByteArrayOutputStream(); o.write(x, 0, cut); if (r.nextBoolean()) { byte[] ins = randSeq(r, del); o.write(ins); o.write(x, cut, x.length - cut); } else { int skip = Math.min(del, x.length - cut); o.write(x, cut + skip, x.length - cut - skip); }
                        alt = o.size() == 0 ? new byte[]{'A'} : o.toByteArray(); break; }
                    default: alt = randSeq(r, 1 + r.nextInt(12));
                }
                for (SWOverhangStrategy s : SWOverhangStrategy.values()) {
                    SWParameters p = params[r.nextInt(it % 4 == 0 ? params.length : 4)];
                    SmithWatermanAlignment a = java.align(ref, alt, p, s);
                    String natS = "NA";
                    if (nat != null) {
                        try { SmithWatermanAlignment b = nat.align(ref, alt, p, s); natS = b.getCigar().toString() + "," + b.getAlignmentOffset(); }
                        catch (Throwable t) { natS = "ERR"; }
                        if (!natS.equals(a.getCigar().toString() + "," + a.getAlignmentOffset())) nNatDiff++;
                    }
                    w.println(new String(ref) + "\t" + new String(alt) + "\t" + p.getMatchValue() + "," + p.getMismatchPenalty() + "," + p.getGapOpenPenalty() + "," + p.getGapExtendPenalty()
                            + "\t" + s.name() + "\t" + a.getCigar().toString() + "," + a.getAlignmentOffset() + "\t" + natS);
                    nCases++;
                }
            }
        }
        System.err.println("SW cases: " + nCases + ", native(GKL) results differing from Java: " + nNatDiff);
    }

    // ---------------------------------------------------------------- PairHMM
    static String q33(byte[] q) { byte[] b = new byte[q.length]; for (int i = 0; i < q.length; i++) b[i] = (byte) (q[i] + 33); return new String(b); }
    static byte[] quals(Random r, int n, int mode) {
        byte[] q = new byte[n];
        for (int i = 0; i < n; i++) {
            switch (mode) {
                case 0: q[i] = (byte) (r.nextInt(10) == 0 ? 6 : 18 + r.nextInt(24)); break;   // M2-like after squashing
                case 1: q[i] = (byte) (6 + r.nextInt(88)); break;                               // full range >= 6
                case 2: q[i] = (byte) 30; break;
                case 3: q[i] = (byte) r.nextInt(94); break;                                     // includes < 6
                default: q[i] = (byte) (r.nextInt(4) == 0 ? 6 : 40);
            }
        }
        return q;
    }
    static byte[] fill(int n, int v) { byte[] b = new byte[n]; Arrays.fill(b, (byte) v); return b; }

    static String hex(byte[] q) { StringBuilder sb = new StringBuilder(); for (byte b : q) sb.append(String.format("%02x", b & 0xff)); return sb.toString(); }

    static void hmm(String dir) throws Exception {
        Random r = new Random(5);
        Method m = PairHMM.class.getDeclaredMethod("computeReadLikelihoodGivenHaplotypeLog10", byte[].class, byte[].class, byte[].class, byte[].class, byte[].class, byte[].class, boolean.class, byte[].class);
        m.setAccessible(true);
        LoglessPairHMM java = new LoglessPairHMM();
        java.initialize(1100, 1100);
        com.intel.gkl.pairhmm.IntelPairHmm nat = new com.intel.gkl.pairhmm.IntelPairHmm();
        boolean haveNat = nat.load(null);
        if (!haveNat) System.err.println("native pairhmm unavailable");
        List<ReadDataHolder[]> allReads = new ArrayList<>();
        List<HaplotypeDataHolder[]> allHaps = new ArrayList<>();
        List<Boolean> isProbe = new ArrayList<>();
        // ---- main cases
        for (int it = 0; it < 420; it++) {
            int kind = it % 7;
            int hapLen = it < 30 ? 1 + it : 1 + r.nextInt(it % 40 == 0 ? 1000 : 420);
            byte[] base = (kind == 5) ? repeatSeq(r, hapLen) : randSeq(r, hapLen);
            int nHap = 1 + r.nextInt(4), nRead = 1 + r.nextInt(4);
            byte[][] haps = new byte[nHap][];
            haps[0] = base;
            for (int h = 1; h < nHap; h++) haps[h] = r.nextBoolean() ? mutate(r, base, 0.01, 0.0, 0.0, 1) : mutate(r, base, 0.005, 0.005, 0.005, 10);
            if (it % 25 == 3) haps[0][r.nextInt(hapLen)] = 'N';
            ReadDataHolder[] rds = new ReadDataHolder[nRead];
            for (int k = 0; k < nRead; k++) {
                byte[] src = haps[r.nextInt(nHap)];
                byte[] rb;
                int maxRead = it % 40 == 0 ? 1000 : 300;
                switch (kind) {
                    case 0: rb = sub(r, src, Math.min(src.length, 1 + r.nextInt(150))); break;                         // exact substring
                    case 1: case 5: rb = mutate(r, sub(r, src, Math.min(src.length, 1 + r.nextInt(150))), 0.01, 0.003, 0.003, 6); break;
                    case 2: rb = mutate(r, sub(r, src, 1), 0.05, 0.02, 0.02, 15); break;
                    case 3: rb = randSeq(r, 1 + r.nextInt(maxRead)); break;                                          // unrelated: tiny likelihood -> double fallback
                    case 4: { byte[] x = mutate(r, sub(r, src, 1), 0.02, 0.0, 0.0, 1); byte[] junk = randSeq(r, r.nextInt(40)); // partial overlap with junk tail
                        ByteArrayOutputStream o = new ByteArrayOutputStream(); o.write(x); o.write(junk); rb = o.toByteArray(); break; }
                    default: rb = mutate(r, sub(r, src, 1), 0.15, 0.01, 0.01, 4);                                     // many mismatches: near float threshold
                }
                if (rb.length > maxRead) rb = Arrays.copyOf(rb, maxRead);
                if (it < 30 && k == 0) rb = Arrays.copyOf(rb, Math.min(rb.length, 1 + it % 5));
                if (it % 25 == 7) rb[r.nextInt(rb.length)] = 'N';
                int L = rb.length;
                ReadDataHolder rd = new ReadDataHolder();
                rd.readBases = rb;
                rd.readQuals = quals(r, L, it % 9 == 8 ? 3 : r.nextInt(3) == 0 ? 1 : (r.nextInt(5) == 0 ? 2 : (r.nextInt(5) == 0 ? 4 : 0)));
                int gm = r.nextInt(4);
                rd.insertionGOP = gm < 2 ? fill(L, 45) : gm == 2 ? fill(L, 10 + r.nextInt(50)) : quals(r, L, it % 9 == 8 ? 3 : 1);
                rd.deletionGOP = gm < 2 ? fill(L, 45) : gm == 2 ? fill(L, 10 + r.nextInt(50)) : quals(r, L, it % 9 == 8 ? 3 : 1);
                rd.overallGCP = gm < 3 ? fill(L, 10) : quals(r, L, it % 9 == 8 ? 3 : 1);
                rds[k] = rd;
            }
            HaplotypeDataHolder[] hds = new HaplotypeDataHolder[nHap];
            for (int h = 0; h < nHap; h++) { hds[h] = new HaplotypeDataHolder(); hds[h].haplotypeBases = haps[h]; }
            allReads.add(rds); allHaps.add(hds); isProbe.add(false);
        }
        // ---- probes: tiny problems that isolate the probability tables (qualities over the whole 0..127 range)
        for (int it = 0; it < 3000; it++) {
            int hl = it < 600 ? 1 : 1 + r.nextInt(it < 1500 ? 3 : 12), rl = it < 600 ? 1 : 1 + r.nextInt(it < 1500 ? 3 : 12);
            byte[] alpha = {'A', 'C'};
            HaplotypeDataHolder hd = new HaplotypeDataHolder(); hd.haplotypeBases = new byte[hl];
            for (int i = 0; i < hl; i++) hd.haplotypeBases[i] = alpha[r.nextInt(2)];
            ReadDataHolder rd = new ReadDataHolder();
            rd.readBases = new byte[rl]; rd.readQuals = new byte[rl]; rd.insertionGOP = new byte[rl]; rd.deletionGOP = new byte[rl]; rd.overallGCP = new byte[rl];
            int top = it % 3 == 0 ? 128 : 64;
            for (int i = 0; i < rl; i++) { rd.readBases[i] = alpha[r.nextInt(2)]; rd.readQuals[i] = (byte) r.nextInt(top); rd.insertionGOP[i] = (byte) r.nextInt(top); rd.deletionGOP[i] = (byte) r.nextInt(top); rd.overallGCP[i] = (byte) r.nextInt(top); }
            if (it < 128) { rd.readQuals[0] = (byte) it; rd.readBases[0] = hd.haplotypeBases[0]; }
            else if (it < 256) { rd.readQuals[0] = (byte) (it - 128); rd.readBases[0] = (byte) (hd.haplotypeBases[0] == 'A' ? 'C' : 'A'); }
            else if (it < 384) { rd.overallGCP[0] = (byte) (it - 256); }
            allReads.add(new ReadDataHolder[]{rd}); allHaps.add(new HaplotypeDataHolder[]{hd}); isProbe.add(true);
        }
        // ---- native results: default (float with double fallback) and forced double precision
        List<double[]> natF = new ArrayList<>(), natD = new ArrayList<>();
        if (haveNat) {
            for (int pass = 0; pass < 2; pass++) {
                PairHMMNativeArguments a = new PairHMMNativeArguments(); a.maxNumberOfThreads = 1; a.useDoublePrecision = pass == 1; nat.initialize(a);
                for (int c = 0; c < allReads.size(); c++) {
                    double[] res = new double[allReads.get(c).length * allHaps.get(c).length];
                    nat.computeLikelihoods(allReads.get(c), allHaps.get(c), res);
                    (pass == 0 ? natF : natD).add(res);
                }
            }
        }
        int n = 0, np = 0;
        try (PrintWriter w = open(dir, "hmm.txt"); PrintWriter wp = open(dir, "hmm_probe.txt")) {
            for (int c = 0; c < allReads.size(); c++) {
                ReadDataHolder[] rds = allReads.get(c); HaplotypeDataHolder[] hds = allHaps.get(c);
                int nHap = hds.length;
                for (int k = 0; k < rds.length; k++) for (int h = 0; h < nHap; h++) {
                    ReadDataHolder rd = rds[k];
                    byte[] hap = hds[h].haplotypeBases;
                    String nf = haveNat ? d(natF.get(c)[k * nHap + h]) : "NA", nd = haveNat ? d(natD.get(c)[k * nHap + h]) : "NA";
                    if (isProbe.get(c)) {
                        // Java's tables reject qualities > 127 for the gap penalties (negative bytes), so no Java value here
                        wp.println(new String(hap) + "\t" + new String(rd.readBases) + "\t" + hex(rd.readQuals) + "\t" + hex(rd.insertionGOP) + "\t" + hex(rd.deletionGOP) + "\t" + hex(rd.overallGCP) + "\t" + nf + "\t" + nd);
                        np++;
                    } else {
                        double jv = (Double) m.invoke(java, hap, rd.readBases, rd.readQuals, rd.insertionGOP, rd.deletionGOP, rd.overallGCP, true, h + 1 < nHap ? hds[h + 1].haplotypeBases : null);
                        w.println(c + "\t" + new String(hap) + "\t" + new String(rd.readBases) + "\t" + q33(rd.readQuals) + "\t" + q33(rd.insertionGOP) + "\t" + q33(rd.deletionGOP) + "\t" + q33(rd.overallGCP)
                                + "\t" + d(jv) + "\t" + nf + "\t" + nd);
                        n++;
                    }
                }
            }
        }
        System.err.println("HMM cases: " + n + ", probes: " + np);
    }

    // Many small random problems evaluated by the native library in float(+fallback) and double mode.
    static void hmmBig(String dir) throws Exception {
        int nCases = Integer.getInteger("hmmbig.n", 40000);
        Random r = new Random(6);
        com.intel.gkl.pairhmm.IntelPairHmm nat = new com.intel.gkl.pairhmm.IntelPairHmm();
        if (!nat.load(null)) throw new RuntimeException("native pairhmm unavailable");
        List<ReadDataHolder> rds = new ArrayList<>(); List<HaplotypeDataHolder> hds = new ArrayList<>();
        for (int it = 0; it < nCases; it++) {
            int hl = 1 + r.nextInt(it % 10 == 0 ? 200 : 40);
            HaplotypeDataHolder hd = new HaplotypeDataHolder(); hd.haplotypeBases = randSeq(r, hl);
            byte[] rb = it % 4 == 0 ? randSeq(r, 1 + r.nextInt(30)) : mutate(r, sub(r, hd.haplotypeBases, 1), 0.05, 0.02, 0.02, 3);
            if (rb.length > 150) rb = Arrays.copyOf(rb, 150);
            int L = rb.length;
            ReadDataHolder rd = new ReadDataHolder();
            rd.readBases = rb; rd.readQuals = quals(r, L, it % 3 == 0 ? 0 : 1);
            int gm = r.nextInt(3);
            rd.insertionGOP = gm == 0 ? fill(L, 45) : quals(r, L, 1); rd.deletionGOP = gm == 0 ? fill(L, 45) : quals(r, L, 1); rd.overallGCP = gm < 2 ? fill(L, 10) : quals(r, L, 1);
            rds.add(rd); hds.add(hd);
        }
        double[][] res = new double[2][nCases];
        for (int pass = 0; pass < 2; pass++) {
            PairHMMNativeArguments a = new PairHMMNativeArguments(); a.maxNumberOfThreads = 1; a.useDoublePrecision = pass == 1; nat.initialize(a);
            for (int c = 0; c < nCases; c++) { double[] o = new double[1]; nat.computeLikelihoods(new ReadDataHolder[]{rds.get(c)}, new HaplotypeDataHolder[]{hds.get(c)}, o); res[pass][c] = o[0]; }
        }
        try (PrintWriter w = open(dir, "hmm_big.txt")) {
            for (int c = 0; c < nCases; c++) { ReadDataHolder rd = rds.get(c);
                w.println(new String(hds.get(c).haplotypeBases) + "\t" + new String(rd.readBases) + "\t" + hex(rd.readQuals) + "\t" + hex(rd.insertionGOP) + "\t" + hex(rd.deletionGOP) + "\t" + hex(rd.overallGCP) + "\t" + d(res[0][c]) + "\t" + d(res[1][c])); }
        }
    }
}

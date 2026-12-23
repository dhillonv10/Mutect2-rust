// Generates tests/data/java_math.tsv.gz: ground truth from the real GATK 4.6.1.0 jar (commons-math3 3.5, JDK 21).
// run: java -cp gatk-package-4.6.1.0-local.jar MathFixture.java | gzip -9 > ../data/java_math.tsv.gz
import java.util.*;
import org.apache.commons.math3.special.*;
import org.apache.commons.math3.util.*;
import org.apache.commons.math3.distribution.BinomialDistribution;
import org.broadinstitute.hellbender.tools.walkers.validation.basicshortmutpileup.BetaBinomialDistribution;
import org.broadinstitute.hellbender.utils.OptimizationUtils;
import org.broadinstitute.hellbender.utils.MathUtils;

public class MathFixture {
  static String h(double d) { return Long.toHexString(Double.doubleToRawLongBits(d)); }
  static void p(String f, double r, double... a) {
    StringBuilder sb = new StringBuilder(f);
    for (double x : a) sb.append('\t').append(h(x));
    sb.append('\t').append(h(r));
    System.out.println(sb);
  }
  public static void main(String[] args) {
    Random r = new Random(20240601);
    for (int i = 0; i < 6000; i++) {
      double u = r.nextDouble();
      double x;
      switch (i % 6) { case 0: x = u; break; case 1: x = 0.99 + u * 0.02; break; case 2: x = u * 1e-5; break; case 3: x = u * 5000; break; case 4: x = Math.exp((u - 0.5) * 1400); break; default: x = 1 + u * 30; }
      p("fm_log", FastMath.log(x), x);
      double y; switch (i % 3) { case 0: y = (u - 0.5) * 20; break; case 1: y = (u - 0.5) * 1500; break; default: y = (u - 0.5) * 1e-3; }
      p("fm_exp", FastMath.exp(y), y);
      double z; switch (i % 4) { case 0: z = u - 0.999; break; case 1: z = (u - 0.5) * 1e-5; break; case 2: z = u * 100; break; default: z = (u - 0.5) * 2e-6; }
      p("fm_log1p", FastMath.log1p(z), z);
      double g; switch (i % 5) { case 0: g = u * 0.6; break; case 1: g = 0.5 + u * 2.1; break; case 2: g = 2.5 + u * 5.6; break; case 3: g = 8 + u * 300; break; default: g = u * 1e5; }
      p("log_gamma", Gamma.logGamma(g), g);
      p("digamma", Gamma.digamma(g), g);
      double gg = u * 20; if (gg > 0) p("gamma", Gamma.gamma(gg), gg);
    }
    double[] scales = {0.9, 2.5, 9.0, 40.0, 1500.0, 60000.0};
    for (int i = 0; i < 6000; i++) {
      double a = r.nextDouble() * scales[r.nextInt(scales.length)] + 1e-3;
      double b = r.nextDouble() * scales[r.nextInt(scales.length)] + 1e-3;
      p("log_beta", Beta.logBeta(a, b), a, b);
      double x = r.nextDouble();
      if (i % 2 == 0) { double a2 = Math.min(a, 3000), b2 = Math.min(b, 3000); p("reg_beta", Beta.regularizedBeta(x, a2, b2), x, a2, b2); }
    }
    int[] ns = {1, 2, 5, 20, 66, 67, 100, 500, 1029, 1030, 2000, 5000};
    for (int i = 0; i < 5000; i++) {
      int n = i < 500 ? r.nextInt(70) : ns[r.nextInt(ns.length)] + r.nextInt(30);
      int k = r.nextInt(n + 1);
      p("binom_coef_log", CombinatoricsUtils.binomialCoefficientLog(n, k), n, k);
      double pr; switch (i % 4) { case 0: pr = r.nextDouble(); break; case 1: pr = r.nextDouble() * 0.01; break; case 2: pr = 0.5; break; default: pr = 1 - r.nextDouble() * 0.05; }
      BinomialDistribution bd = new BinomialDistribution(null, n, pr);
      p("binom_logp", bd.logProbability(k), n, k, pr);
      p("binom_p", bd.probability(k), n, k, pr);
      p("binom_cdf", bd.cumulativeProbability(k - 1), n, k - 1, pr);
      double al = 1 + r.nextDouble() * scales[r.nextInt(4)], be = 0.5 + r.nextDouble() * scales[r.nextInt(scales.length)];
      if (i % 7 == 0) { al = 1; be = 1; } if (i % 7 == 1) { al = 10; be = 1; }
      p("betabinom_logp", new BetaBinomialDistribution(null, al, be, n).logProbability(k), al, be, n, k);
    }
    for (int i = 0; i < 300; i++) {
      final double c = 0.01 + r.nextDouble() * 99, s = 0.1 + r.nextDouble() * 30, q = r.nextDouble();
      double arg = OptimizationUtils.max(x -> -Math.abs(x - c) * q - (x - c) * (x - c) / s + Math.sin(x) * q, 0.01, 100, 1.0, 0.01, 0.01, 100).getPoint();
      p("brent", arg, c, s, q);
    }
    for (int i = 0; i < 3000; i++) {
      double u = r.nextDouble(), v;
      switch (i % 6) { case 0: v = u; break; case 1: v = -u * 20; break; case 2: v = u * 1e-5; break; case 3: v = u * 1e9; break; case 4: v = Math.round(u * 1000) / 1000.0; break; default: v = Math.exp((u - 0.5) * 100); }
      System.out.println("to_string\t" + h(v) + "\t" + Double.toString(v));
      System.out.println("round3\t" + h(v) + "\t" + h(MathUtils.roundToNDecimalPlaces(v, 3)));
      System.out.println("round2\t" + h(v) + "\t" + h(MathUtils.roundToNDecimalPlaces(v, 2)));
      if (Math.abs(v) < 1e6) System.out.println("fmt\t" + h(v) + "\t" + String.format("%.4f %.2f %.3f", v, v, v));
    }
    double[] sp = {0.0, -0.0, 1.0, 100.0, 1e7, 1e-3, 9.999e-4, 1.0E23, 123456.7, 1234567.0, 12345678.0, Double.MIN_VALUE, Double.MAX_VALUE, 0.001, 0.5, 2.0/3, 1e21, 1e22};
    for (double v : sp) System.out.println("to_string\t" + h(v) + "\t" + Double.toString(v));
  }
}

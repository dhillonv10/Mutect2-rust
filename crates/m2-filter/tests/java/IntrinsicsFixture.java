// Ground truth for java.lang.Math.{log,exp,log10,pow,log1p,expm1} (JDK 21, x86-64).
// run: java IntrinsicsFixture.java 4000 7   (appended to ../data/java_math.tsv.gz after the MathFixture output)
import java.util.*;
import java.io.*;
public class IntrinsicsFixture {
  static String h(double d) { return Long.toHexString(Double.doubleToRawLongBits(d)); }
  public static void main(String[] a) throws Exception {
    int n = Integer.parseInt(a[0]); long seed = Long.parseLong(a[1]);
    Random r = new Random(seed);
    PrintStream o = new PrintStream(new BufferedOutputStream(System.out, 1 << 20));
    double[] sp = {0.0, -0.0, 1.0, -1.0, 2.0, 0.5, 10.0, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, Double.NaN, Double.MIN_VALUE, Double.MAX_VALUE, Double.MIN_NORMAL, 1e-310, -1e-310, 709.78, 709.79, -745.13, -745.14, -708.4, 1e300, 1e-300, 3.0, -2.0, 0.1, 100.0, 1024.0, 1e-5};
    for (double x : sp) {
      o.println("jm_log\t" + h(x) + "\t" + h(Math.log(x)));
      o.println("jm_exp\t" + h(x) + "\t" + h(Math.exp(x)));
      o.println("jm_log10\t" + h(x) + "\t" + h(Math.log10(x)));
      o.println("jm_log1p\t" + h(x) + "\t" + h(Math.log1p(x)));
      o.println("jm_expm1\t" + h(x) + "\t" + h(Math.expm1(x)));
      for (double y : sp) o.println("jm_pow\t" + h(x) + "\t" + h(y) + "\t" + h(Math.pow(x, y)));
    }
    for (int i = 0; i < n; i++) {
      double u = r.nextDouble(), x;
      switch (i % 8) { case 0: x = u; break; case 1: x = 1 - u * 1e-3; break; case 2: x = 1 + u * 1e-3; break; case 3: x = u * 1e-6; break; case 4: x = 1 + u * 1000; break;
        case 5: x = Double.longBitsToDouble(r.nextLong() & 0x7fffffffffffffffL); break; case 6: x = Math.exp(-u * 700); break; default: x = u * 1e-310; }
      o.println("jm_log\t" + h(x) + "\t" + h(Math.log(x)));
      o.println("jm_log10\t" + h(x) + "\t" + h(Math.log10(x)));
      double y;
      switch (i % 8) { case 0: y = -u * 50; break; case 1: y = -u; break; case 2: y = (u - 0.5) * 1e-3; break; case 3: y = -u * 750; break; case 4: y = u * 710; break;
        case 5: y = Double.longBitsToDouble(r.nextLong()); break; case 6: y = (u - 0.5) * 20; break; default: y = -700 - u * 50; }
      o.println("jm_exp\t" + h(y) + "\t" + h(Math.exp(y)));
      double z;
      switch (i % 6) { case 0: z = -u; break; case 1: z = (u - 0.5) * 1e-4; break; case 2: z = u * 10; break; case 3: z = -1 + u * 1e-6; break; case 4: z = Double.longBitsToDouble(r.nextLong()); break; default: z = (u - 0.5); }
      o.println("jm_log1p\t" + h(z) + "\t" + h(Math.log1p(z)));
      double w;
      switch (i % 6) { case 0: w = -u * 40; break; case 1: w = (u - 0.5) * 1e-4; break; case 2: w = (u - 0.5) * 3; break; case 3: w = u * 720; break; case 4: w = Double.longBitsToDouble(r.nextLong()); break; default: w = -u * 0.7; }
      o.println("jm_expm1\t" + h(w) + "\t" + h(Math.expm1(w)));
      double pb, pe;
      switch (i % 8) { case 0: pb = 10; pe = -u * 12; break; case 1: pb = 10; pe = (r.nextInt(940)) / -10.0; break; case 2: pb = 10; pe = (u - 0.5) * 640; break; case 3: pb = 10; pe = -r.nextInt(200000) / 1000.0; break;
        case 4: pb = u * 10; pe = (r.nextDouble() - 0.5) * 60; break; case 5: pb = Double.longBitsToDouble(r.nextLong()); pe = Double.longBitsToDouble(r.nextLong()); break;
        case 6: pb = 1 + (u - 0.5) * 1e-3; pe = (r.nextDouble() - 0.5) * 1e6; break; default: pb = r.nextInt(50) - 10; pe = r.nextInt(40) - 20 + (r.nextInt(3) == 0 ? 0.5 : 0); }
      o.println("jm_pow\t" + h(pb) + "\t" + h(pe) + "\t" + h(Math.pow(pb, pe)));
    }
    o.flush();
  }
}

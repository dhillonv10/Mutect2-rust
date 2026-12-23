// Generates tests/data/llr_af_prior.txt for tests/java_fixtures.rs by running the real GATK 4.6.1.0 code
// (Mutect2Engine.logLikelihoodRatio with the allele-fraction prior SomaticReferenceConfidenceModel builds):
//   java -cp gatk-package-4.6.1.0-local.jar LlrGen.java <out.txt> <nCases> <seed>
// Per line: "<minAF as hex double> <refCount> <result as hex double> <alt quals...>"
import it.unimi.dsi.fastutil.bytes.ByteArrayList;
import org.broadinstitute.hellbender.tools.walkers.mutect.Mutect2Engine;
import org.broadinstitute.hellbender.tools.walkers.readorientation.BetaDistributionShape;

import java.io.*;
import java.util.*;

public class LlrGen {
    static String hex(double d) { return Long.toHexString(Double.doubleToRawLongBits(d)); }
    public static void main(String[] args) throws Exception {
        final PrintWriter out = new PrintWriter(new FileWriter(args[0]));
        final int n = Integer.parseInt(args[1]);
        final Random rnd = new Random(Long.parseLong(args[2]));
        final double[] minAFs = {0.0, 0.01, 0.05, 1e-4, 0.3, 0.5};
        for (int c = 0; c < n; c++) {
            final double minAF = minAFs[rnd.nextInt(minAFs.length)];
            final int refCount = rnd.nextInt(4) == 0 ? rnd.nextInt(3) : rnd.nextInt(400);
            final int nAlt = rnd.nextInt(3) == 0 ? 0 : rnd.nextInt(rnd.nextInt(4) == 0 ? 150 : 6);
            final ByteArrayList quals = new ByteArrayList();
            for (int i = 0; i < nAlt; i++) quals.add((byte) (rnd.nextInt(10) == 0 ? 16 : 7 + rnd.nextInt(35)));
            // SomaticReferenceConfidenceModel: afPrior = minAF == 0 ? Optional.empty() : Optional.of(new BetaDistributionShape(1 - Math.log(2)/Math.log(minAF), 1))
            final Optional<BetaDistributionShape> afPrior = minAF == 0.0 ? Optional.empty() : Optional.of(new BetaDistributionShape(1 - Math.log(2) / Math.log(minAF), 1));
            final double r = Mutect2Engine.logLikelihoodRatio(refCount, quals, 1, afPrior);
            final StringBuilder sb = new StringBuilder(hex(minAF) + " " + refCount + " " + hex(r));
            for (int i = 0; i < nAlt; i++) sb.append(' ').append(quals.getByte(i));
            out.println(sb);
        }
        out.close();
    }
}

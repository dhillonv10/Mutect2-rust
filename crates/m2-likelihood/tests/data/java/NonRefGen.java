// Generates tests/data/nonref.txt for tests/non_ref_allele_java.rs by running the real GATK 4.6.1.0 class
// (AlleleLikelihoods.addNonReferenceAllele):
//   java -cp gatk-package-4.6.1.0-local.jar NonRefGen.java <out.txt> <nCases> <seed>
// Per case: "C <nAlleles> <refIndex or -1> <nReads>", then nAlleles lines "V <hex doubles>" (input) and
// nAlleles + 1 lines "O <hex doubles>" (output; the last row is <NON_REF>).
import htsjdk.variant.variantcontext.Allele;
import org.broadinstitute.hellbender.utils.genotyper.*;
import org.broadinstitute.hellbender.utils.read.*;

import java.io.*;
import java.util.*;

public class NonRefGen {
    static String hex(double d) { return Long.toHexString(Double.doubleToRawLongBits(d)); }
    public static void main(String[] args) throws Exception {
        final PrintWriter out = new PrintWriter(new FileWriter(args[0]));
        final int n = Integer.parseInt(args[1]);
        final Random rnd = new Random(Long.parseLong(args[2]));
        final String[] bases = {"A", "C", "G", "T", "AC", "AG", "AT", "ACC"};
        for (int c = 0; c < n; c++) {
            final int nAlleles = 1 + rnd.nextInt(6);
            final int refIndex = rnd.nextInt(5) == 0 ? -1 : rnd.nextInt(nAlleles);
            final int nReads = rnd.nextInt(9);
            final int mode = rnd.nextInt(4);
            final List<Allele> alleles = new ArrayList<>();
            for (int a = 0; a < nAlleles; a++) alleles.add(Allele.create(bases[a], a == refIndex));
            final List<GATKRead> reads = new ArrayList<>();
            for (int r = 0; r < nReads; r++) reads.add(ArtificialReadUtils.createArtificialRead(("ACGT").getBytes(), new byte[]{30, 30, 30, 30}, "4M"));
            final Map<String, List<GATKRead>> m = new HashMap<>();
            m.put("s", reads);
            final AlleleLikelihoods<GATKRead, Allele> lk = new AlleleLikelihoods<>(new IndexedSampleList("s"), new IndexedAlleleList<>(alleles), m);
            final LikelihoodMatrix<GATKRead, Allele> mat = lk.sampleMatrix(0);
            out.println("C " + nAlleles + " " + refIndex + " " + nReads);
            for (int a = 0; a < nAlleles; a++) {
                final StringBuilder sb = new StringBuilder("V");
                for (int r = 0; r < nReads; r++) {
                    final double v;
                    switch (mode) {
                        case 0: v = -rnd.nextDouble() * 20; break;
                        case 1: v = -rnd.nextInt(4) * 0.5; break;                                   // many ties
                        case 2: v = rnd.nextInt(6) == 0 ? Double.NEGATIVE_INFINITY : -rnd.nextInt(5) * 0.23; break;
                        default: v = rnd.nextInt(7) == 0 ? Double.NaN : -rnd.nextDouble() * 3; break;
                    }
                    mat.set(a, r, v);
                    sb.append(' ').append(hex(v));
                }
                out.println(sb);
            }
            lk.addNonReferenceAllele(Allele.NON_REF_ALLELE);
            final LikelihoodMatrix<GATKRead, Allele> res = lk.sampleMatrix(0);
            if (res.numberOfAlleles() != nAlleles + 1 || res.indexOfAllele(Allele.NON_REF_ALLELE) != nAlleles) throw new IllegalStateException();
            for (int a = 0; a <= nAlleles; a++) {
                final StringBuilder sb = new StringBuilder("O");
                for (int r = 0; r < nReads; r++) sb.append(' ').append(hex(res.get(a, r)));
                out.println(sb);
            }
        }
        out.close();
    }
}

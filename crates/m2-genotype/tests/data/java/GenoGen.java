package org.broadinstitute.hellbender.tools.walkers.mutect;

import htsjdk.variant.variantcontext.*;
import htsjdk.variant.vcf.VCFEncoder;
import org.apache.commons.lang3.tuple.Pair;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.GenoGenHC;
import org.broadinstitute.hellbender.utils.variant.GATKVariantContextUtils;

import java.io.*;
import java.util.*;
import java.util.stream.Collectors;

/**
 * Generates tests/data/genogen.txt from the real GATK 4.6.1.0 / htsjdk classes.
 *   javac -nowarn -cp $JAR -d classes GenoGen.java GenoGenHC.java && java -cp classes:$JAR org.broadinstitute.hellbender.tools.walkers.mutect.GenoGen out.txt [scale]
 */
public final class GenoGen {
    static final byte[] B = "ACGT".getBytes();

    static String rs(final Random rnd, final int len, final int alphabet) {
        final StringBuilder sb = new StringBuilder();
        for (int i = 0; i < len; i++) sb.append((char) B[rnd.nextInt(alphabet)]);
        return sb.toString();
    }

    public static void main(final String[] args) throws IOException {
        final int scale = args.length > 1 ? Integer.parseInt(args[1]) : 1;
        final Random rnd = new Random(20241224);
        try (PrintWriter out = new PrintWriter(new BufferedWriter(new FileWriter(args[0])))) {
            // ---- VCFEncoder.formatVCFDouble
            for (int i = 0; i < 2500 * scale; i++) {
                double d;
                switch (rnd.nextInt(8)) {
                    case 0: d = rnd.nextDouble(); break;
                    case 1: d = rnd.nextDouble() * 100; break;
                    case 2: d = -rnd.nextDouble() * 50; break;
                    case 3: d = Math.pow(10, -rnd.nextDouble() * 25); break;
                    case 4: d = Math.round(rnd.nextDouble() * 100000) / 1000.0; break;            // decimal ties x.xx5
                    case 5: d = Math.round(rnd.nextDouble() * 10000) / 10000.0; break;            // 0.xxx5 ties
                    case 6: d = -Math.round(rnd.nextDouble() * 100000) / 10000.0 * Math.pow(10, rnd.nextInt(5) - 2); break; // sci ties
                    default: d = Math.log10(rnd.nextDouble()) * (rnd.nextBoolean() ? 1 : -1) * Math.pow(10, rnd.nextInt(4)); break;
                }
                out.println("FMT\t" + Long.toHexString(Double.doubleToRawLongBits(d)) + "\t" + VCFEncoder.formatVCFDouble(d));
            }
            for (final double d : new double[]{0.0, -0.0, 1.0, 0.01, 0.0099995, 0.9995, 0.99949999, 1e-20, 9.9999e-21, -1e-20, 99.995, 0.125, 1.005, 6.0, 7.301029995663981,
                    Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, 1e15, 123456789.125, Double.MIN_VALUE, -Double.MIN_VALUE, 2e-3, 5.6843418860808015E-14, 1.0E23, 9.995e-5, -9.9995, -0.99995}) {
                out.println("FMT\t" + Long.toHexString(Double.doubleToRawLongBits(d)) + "\t" + VCFEncoder.formatVCFDouble(d));
            }

            // ---- GATKVariantContextUtils.trimAlleles(vc, true, true) and (vc, false, true)
            for (int i = 0; i < 600 * scale; i++) {
                final int alphabet = 1 + rnd.nextInt(4);
                final String prefix = rs(rnd, rnd.nextInt(3), alphabet), suffix = rs(rnd, rnd.nextInt(4), alphabet);
                final LinkedHashSet<String> als = new LinkedHashSet<>();
                final int nAl = 2 + rnd.nextInt(3);
                int guard = 0;
                while (als.size() < nAl && guard++ < 100) {
                    final String core = rs(rnd, (als.isEmpty() ? 1 : 0) + rnd.nextInt(4), alphabet);
                    final String a = prefix + core + suffix;
                    if (!a.isEmpty()) als.add(a);
                }
                if (als.size() < 2) continue;
                final List<String> list = new ArrayList<>(als);
                final List<Allele> alleles = new ArrayList<>();
                for (int k = 0; k < list.size(); k++) alleles.add(Allele.create(list.get(k), k == 0));
                final int start = 1000 + rnd.nextInt(100);
                final VariantContext vc = new VariantContextBuilder("x", "20", start, start + list.get(0).length() - 1, alleles).make();
                for (final boolean fwd : new boolean[]{true, false}) {
                    String res;
                    try {
                        final VariantContext t = GATKVariantContextUtils.trimAlleles(vc, fwd, true);
                        res = t.getStart() + "\t" + t.getAlleles().stream().map(Allele::getDisplayString).collect(Collectors.joining(","));
                    } catch (final RuntimeException e) { res = "EXC\t-"; }
                    out.println("TRIM\t" + start + "\t" + String.join(",", list) + "\t" + (fwd ? 1 : 0) + "\t" + res);
                }
            }

            // ---- GATKVariantContextUtils.getNumTandemRepeatUnits(ref, alts, refBasesStartingAtVCWithoutPad)
            for (int i = 0; i < 800 * scale; i++) {
                final int alphabet = 1 + rnd.nextInt(3);
                final String unit = rs(rnd, 1 + rnd.nextInt(4), alphabet);
                final int reps = rnd.nextInt(8);
                final String tail = rs(rnd, rnd.nextInt(12), 4);
                final StringBuilder ctx = new StringBuilder();
                for (int k = 0; k < reps; k++) ctx.append(unit);
                ctx.append(tail);
                final String pad = rs(rnd, 1, 4);
                final int nAlt = 1 + rnd.nextInt(2);
                // ref allele: pad + some leading context bases; alts: expansions / contractions / random
                final int refLen = Math.min(ctx.length(), rnd.nextInt(3) * unit.length() + (rnd.nextInt(5) == 0 ? 1 : 0));
                final String refAllele = pad + ctx.substring(0, refLen);
                final LinkedHashSet<String> alts = new LinkedHashSet<>();
                int guard = 0;
                while (alts.size() < nAlt && guard++ < 50) {
                    String a;
                    switch (rnd.nextInt(4)) {
                        case 0: { final StringBuilder x = new StringBuilder(pad); final int k = rnd.nextInt(4); for (int q = 0; q < k; q++) x.append(unit); a = x.toString(); break; }
                        case 1: a = pad + rs(rnd, rnd.nextInt(4), alphabet); break;
                        case 2: a = refAllele + unit; break;
                        default: a = pad + ctx.substring(0, Math.min(ctx.length(), rnd.nextInt(6))); break;
                    }
                    if (!a.equals(refAllele)) alts.add(a);
                }
                if (alts.isEmpty()) continue;
                final String remaining = ctx.toString();   // reference bases right after the padding base
                String res;
                try {
                    final Pair<List<Integer>, byte[]> r = GATKVariantContextUtils.getNumTandemRepeatUnits(Allele.create(refAllele, true),
                            alts.stream().map(a -> Allele.create(a, false)).collect(Collectors.toList()), remaining.getBytes());
                    res = r == null ? "NULL\t-" : r.getLeft().stream().map(String::valueOf).collect(Collectors.joining(",")) + "\t" + new String(r.getRight());
                } catch (final RuntimeException e) { res = "EXC\t-"; }
                out.println("STR\t" + refAllele + "\t" + String.join(",", alts) + "\t" + (remaining.isEmpty() ? "-" : remaining) + "\t" + res);
            }

            // ---- SomaticGenotypingEngine.getGermlineAltAlleleFrequencies
            for (int i = 0; i < 600 * scale; i++) {
                final String context = rs(rnd, 6, 2 + rnd.nextInt(3));
                final java.util.function.Supplier<List<String>> mk = () -> {
                    final int refLen = 1 + rnd.nextInt(4);
                    final String ref = context.substring(0, refLen);
                    final LinkedHashSet<String> s = new LinkedHashSet<>();
                    final int nAlt = 1 + rnd.nextInt(3);
                    int g = 0;
                    while (s.size() < nAlt && g++ < 50) {
                        final String a;
                        switch (rnd.nextInt(3)) {
                            case 0: a = rs(rnd, 1, 4) + ref.substring(1); break;                       // SNP at first base
                            case 1: a = context.substring(0, 1) + ref.substring(Math.min(ref.length(), 1 + rnd.nextInt(3))); break; // deletion
                            default: a = context.substring(0, 1) + rs(rnd, 1 + rnd.nextInt(2), 4) + ref.substring(1); break; // insertion
                        }
                        if (!a.equals(ref)) s.add(a);
                    }
                    final List<String> l = new ArrayList<>(); l.add(ref); l.addAll(s); return l;
                };
                final List<String> all = mk.get();
                if (all.size() < 2) continue;
                final double def = rnd.nextBoolean() ? 1e-6 : 5e-8;
                final int nVc = rnd.nextInt(3);
                final List<VariantContext> vcs = new ArrayList<>();
                final StringBuilder desc = new StringBuilder();
                for (int v = 0; v < nVc; v++) {
                    final List<String> g = mk.get();
                    if (g.size() < 2) continue;
                    final List<Allele> ga = new ArrayList<>();
                    for (int k = 0; k < g.size(); k++) ga.add(Allele.create(g.get(k), k == 0));
                    final VariantContextBuilder b = new VariantContextBuilder("g", "20", 500, 500 + g.get(0).length() - 1, ga);
                    String afText = "-";
                    final int mode = rnd.nextInt(10);
                    if (mode != 0) {
                        final int nAf = mode == 1 ? g.size() : g.size() - 1;     // mode 1: wrong length
                        final List<String> afs = new ArrayList<>();
                        for (int k = 0; k < nAf; k++) afs.add(rnd.nextInt(8) == 0 ? "." : String.valueOf(Math.round(rnd.nextDouble() * 1e6) / 1e6));
                        afText = String.join(",", afs);
                        if (afs.size() == 1) b.attribute("AF", afs.get(0)); else b.attribute("AF", afs);   // as the VCF codec stores them
                    }
                    vcs.add(b.make());
                    desc.append('\t').append(g.get(0)).append('|').append(String.join(",", g.subList(1, g.size()))).append('|').append(afText);
                }
                final List<Allele> aa = new ArrayList<>();
                for (int k = 0; k < all.size(); k++) aa.add(Allele.create(all.get(k), k == 0));
                String res;
                try {
                    final double[] r = SomaticGenotypingEngine.getGermlineAltAlleleFrequencies(aa, vcs, def);
                    res = Arrays.stream(r).mapToObj(x -> Long.toHexString(Double.doubleToRawLongBits(x))).collect(Collectors.joining(","));
                } catch (final RuntimeException e) { res = "EXC"; }
                out.println("GAF\t" + String.join(",", all) + "\t" + Long.toHexString(Double.doubleToRawLongBits(def)) + "\t" + res + "\t" + vcs.size() + desc);
            }

            GenoGenHC.phase(out, rnd, 800 * scale);
            GenoGenHC.merge(out, rnd, 250 * scale);
        }
    }
}

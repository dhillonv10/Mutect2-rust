package org.broadinstitute.hellbender.tools.walkers.haplotypecaller;

import htsjdk.samtools.TextCigarCodec;
import htsjdk.variant.variantcontext.*;
import org.apache.commons.lang3.tuple.Pair;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.haplotype.EventMap;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;

import java.io.PrintWriter;
import java.util.*;
import java.util.stream.Collectors;

/** Fixture generator for the package-private phasing / allele-mapper code (run through GenoGen). */
public final class GenoGenHC {
    static final byte[] B = "ACGT".getBytes();

    public static void phase(final PrintWriter out, final Random rnd, final int n) {
        for (int c = 0; c < n; c++) {
            final int nCalls = 1 + rnd.nextInt(6);
            final int nHaps = 1 + rnd.nextInt(5);
            final List<Haplotype> haps = new ArrayList<>();
            for (int h = 0; h < nHaps; h++) {
                final byte[] b = new byte[8];
                for (int i = 0; i < 8; i++) b[i] = B[(h >> (2 * (i % 4))) & 3 ^ (i < 4 ? 0 : 1)];
                b[0] = B[h % 4]; b[1] = B[(h / 4) % 4];
                haps.add(new Haplotype(b, false));
            }
            final List<VariantContext> calls = new ArrayList<>();
            final Map<VariantContext, Set<Haplotype>> map = new HashMap<>();
            final StringBuilder sb = new StringBuilder("PHASE\t" + nCalls + "\t");
            final int style = rnd.nextInt(3);
            for (int i = 0; i < nCalls; i++) {
                final VariantContext vc = new VariantContextBuilder("x", "20", 100 + i, 100 + i, Arrays.asList(Allele.create("A", true), Allele.create("C", false))).make();
                calls.add(vc);
                final Set<Haplotype> set = new HashSet<>();
                final List<Integer> idx = new ArrayList<>();
                for (int h = 0; h < nHaps; h++) {
                    final boolean in = style == 0 ? rnd.nextBoolean() : style == 1 ? rnd.nextInt(4) != 0 : (h == rnd.nextInt(nHaps));
                    if (in) { set.add(haps.get(h)); idx.add(h); }
                }
                map.put(vc, set);
                sb.append(i > 0 ? " " : "").append(idx.isEmpty() ? "-" : idx.stream().map(String::valueOf).collect(Collectors.joining(",")));
            }
            final Map<VariantContext, Pair<Integer, AssemblyBasedCallerUtils.PhaseGroup>> res = AssemblyBasedCallerUtils.constructPhaseSetMapping(calls, map);
            sb.append('\t');
            for (int i = 0; i < nCalls; i++) {
                final Pair<Integer, AssemblyBasedCallerUtils.PhaseGroup> p = res.get(calls.get(i));
                sb.append(i > 0 ? " " : "").append(p == null ? "-" : p.getLeft() + ":" + p.getRight().getDescription());
            }
            out.println(sb);
        }
    }

    public static void merge(final PrintWriter out, final Random rnd, final int n) {
        for (int c = 0; c < n; c++) {
            final int L = 40;
            final byte[] ref = new byte[L];
            // low-complexity reference so that different events collide / share representations
            final int alphabet = 2 + rnd.nextInt(3);
            for (int i = 0; i < L; i++) ref[i] = B[rnd.nextInt(alphabet)];
            final SimpleInterval refLoc = new SimpleInterval("20", 1, L);
            final int maxMnp = rnd.nextInt(3);
            final int nHaps = 2 + rnd.nextInt(6);
            final List<Haplotype> haps = new ArrayList<>();
            final Set<String> seen = new HashSet<>();
            final Haplotype refHap = new Haplotype(ref.clone(), true);
            refHap.setCigar(TextCigarCodec.decode(L + "M")); refHap.setAlignmentStartHapwrtRef(0); refHap.setGenomeLocation(refLoc);
            haps.add(refHap); seen.add(new String(ref));
            for (int h = 1; h < nHaps; h++) {
                final StringBuilder bases = new StringBuilder();
                final StringBuilder cigar = new StringBuilder();
                int pos = 0; // 0-based ref index of the next unconsumed base
                int m = 0;
                final int nEv = 1 + rnd.nextInt(3);
                int next = 12 + rnd.nextInt(6);
                for (int e = 0; e < nEv && next < L - 8; e++) {
                    // copy matching bases up to next
                    while (pos < next) { bases.append((char) ref[pos++]); m++; }
                    final int type = rnd.nextInt(4);
                    if (type == 0) { // SNP
                        byte b; do { b = B[rnd.nextInt(4)]; } while (b == ref[pos]);
                        bases.append((char) b); pos++; m++;
                    } else if (type == 1) { // insertion before pos
                        final int len = 1 + rnd.nextInt(3);
                        if (m > 0) { cigar.append(m).append('M'); m = 0; }
                        for (int i = 0; i < len; i++) bases.append((char) B[rnd.nextInt(alphabet)]);
                        cigar.append(len).append('I');
                        bases.append((char) ref[pos++]); m++;
                    } else if (type == 2) { // deletion starting at pos
                        final int len = 1 + rnd.nextInt(4);
                        if (m > 0) { cigar.append(m).append('M'); m = 0; }
                        cigar.append(len).append('D');
                        pos += len;
                        bases.append((char) ref[pos++]); m++;
                    } else { // two adjacent or nearby SNPs (MNP candidates)
                        for (int k = 0; k < 2; k++) {
                            byte b; do { b = B[rnd.nextInt(4)]; } while (b == ref[pos]);
                            bases.append((char) b); pos++; m++;
                            if (k == 0) { final int gap = rnd.nextInt(3); for (int g = 0; g < gap; g++) { bases.append((char) ref[pos++]); m++; } }
                        }
                    }
                    next = pos + rnd.nextInt(4);
                }
                while (pos < L) { bases.append((char) ref[pos++]); m++; }
                if (m > 0) cigar.append(m).append('M');
                if (!seen.add(bases.toString())) continue;
                final Haplotype hap = new Haplotype(bases.toString().getBytes(), false);
                hap.setCigar(TextCigarCodec.decode(cigar.toString())); hap.setAlignmentStartHapwrtRef(0); hap.setGenomeLocation(refLoc);
                haps.add(hap);
            }
            try {
                EventMap.buildEventMapsForHaplotypes(haps, ref, refLoc, false, maxMnp);
            } catch (final RuntimeException ex) { continue; }
            final StringBuilder sb = new StringBuilder();
            sb.append("MERGE\t").append(new String(ref)).append('\t').append(maxMnp).append('\t').append(haps.size()).append('\n');
            for (final Haplotype h : haps) sb.append("HAP\t").append(h.getCigar()).append('\t').append(new String(h.getBases())).append('\n');
            boolean ok = true;
            for (final int loc : EventMap.getEventStartPositions(haps)) {
                try {
                    final List<VariantContext> events = AssemblyBasedCallerUtils.getVariantsFromActiveHaplotypes(loc, haps, false);
                    final VariantContext merged = AssemblyBasedCallerUtils.makeMergedVariantContext(events);
                    sb.append("RES\t").append(loc).append('\t');
                    if (merged == null) { sb.append("NULL\n"); continue; }
                    sb.append(merged.getAlleles().stream().map(Allele::getDisplayString).collect(Collectors.joining(","))).append('\t');
                    final Map<Allele, List<Haplotype>> mapper = AssemblyBasedCallerUtils.createAlleleMapper(merged, loc, haps, true);
                    sb.append(mapper.entrySet().stream().map(en -> en.getKey().getDisplayString() + "=" +
                            en.getValue().stream().map(h -> String.valueOf(haps.indexOf(h))).collect(Collectors.joining(","))).collect(Collectors.joining(";"))).append('\n');
                } catch (final RuntimeException ex) { ok = false; break; }
            }
            if (ok) { sb.append("ENDMERGE\n"); out.print(sb); }
        }
    }
}

package org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading;

import htsjdk.samtools.Cigar;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWOverhangStrategy;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.graphs.*;
import org.broadinstitute.hellbender.utils.MathUtils;
import org.broadinstitute.hellbender.utils.read.CigarUtils;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAligner;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanJavaAligner;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAlignmentConstants;
import java.io.*;
import java.util.*;

public class GraphFixture {
    static long fnv(long h, String s) { for (byte x : s.getBytes()) { h ^= (x & 0xff); h *= 0x100000001b3L; } h ^= 0xff; h *= 0x100000001b3L; return h; }
    static <V extends BaseVertex, E extends BaseEdge> void dump(PrintWriter out, String tag, BaseGraph<V, E> g, boolean full) {
        Map<V, Integer> idx = new IdentityHashMap<>();
        long h = 0xcbf29ce484222325L;
        List<String> lines = new ArrayList<>();
        for (V v : g.vertexSet()) { idx.put(v, idx.size()); lines.add("V\t" + v.getSequenceString()); }
        for (E e : g.edgeSet()) lines.add("E\t" + idx.get(g.getEdgeSource(e)) + "\t" + idx.get(g.getEdgeTarget(e)) + "\t" + e.getMultiplicity() + "\t" + (e.isRef() ? 1 : 0));
        for (String l : lines) h = fnv(h, l);
        out.println("G\t" + tag + "\t" + g.vertexSet().size() + "\t" + g.edgeSet().size() + "\t" + Long.toHexString(h));
        if (full) for (String l : lines) out.println(l);
    }
    public static void main(String[] args) throws Exception {
        final boolean full = args.length > 2;
        final SmithWatermanAligner aligner = SmithWatermanJavaAligner.getInstance();
        try (BufferedReader in = new BufferedReader(new FileReader(args[0])); PrintWriter out = new PrintWriter(new BufferedWriter(new FileWriter(args[1])))) {
            String line; int caseNo = 0;
            while ((line = in.readLine()) != null) {
                String[] f = line.split("\t");
                byte[] ref = f[1].getBytes(); int n = Integer.parseInt(f[2]);
                List<byte[]> seqs = new ArrayList<>(); List<byte[]> quals = new ArrayList<>();
                for (int i = 0; i < n; i++) { String[] r = in.readLine().split("\t"); seqs.add(r[0].getBytes()); byte[] q = r[1].getBytes(); for (int j = 0; j < q.length; j++) q[j] -= 33; quals.add(q); }
                for (int k : new int[]{10, 25}) {
                    for (int minMatch : new int[]{-1, 2}) {
                    out.println("CASE\t" + caseNo + "\t" + k + "\t" + minMatch);
                    if (ref.length < k) { out.println("FAILED"); continue; }
                    final ReadThreadingGraph g = new ReadThreadingGraph(k, false, (byte) 10, 1, minMatch);
                    g.setThreadingStartOnlyAtExistingVertex(false);
                    g.addSequence("ref", ref, 1, true);
                    for (int i = 0; i < n; i++) {
                        final byte[] s = seqs.get(i), q = quals.get(i);
                        int lastGood = -1;
                        for (int end = 0; end <= s.length; end++) {
                            if (end == s.length || !g.baseIsUsableForAssembly(s[end], q[end])) {
                                final int start = lastGood; final int len = end - start;
                                if (start != -1 && len >= k) g.addSequence("r" + i, "sample", s, start, end, 1, false);
                                lastGood = -1;
                            } else if (lastGood == -1) lastGood = end;
                        }
                    }
                    try { g.buildGraphIfNecessary(); } catch (RuntimeException e) { out.println("THROW\tbuild"); continue; }
                    dump(out, "built", g, full);
                    out.println("LOWQ\t" + (g.isLowQualityGraph() ? 1 : 0) + "\t" + g.getNonUniqueKmers().size());
                    new AdaptiveChainPruner<MultiDeBruijnVertex, MultiSampleEdge>(0.001, MathUtils.log10ToLog(1.0), MathUtils.log10ToLog(4.0), 100).pruneLowWeightChains(g);
                    dump(out, "pruned", g, full);
                    out.println("CYC\t" + (g.hasCycles() ? 1 : 0) + "\t" + (g.isLowQualityGraph() ? 1 : 0));
                    if (g.hasCycles()) continue; // createGraph gives up on this kmer size
                    g.recoverDanglingTails(0, 4, false, aligner, SmithWatermanAlignmentConstants.STANDARD_NGS);
                    dump(out, "tails", g, full);
                    g.recoverDanglingHeads(0, 4, false, aligner, SmithWatermanAlignmentConstants.STANDARD_NGS);
                    dump(out, "heads", g, full);
                    try { g.removePathsNotConnectedToRef(); } catch (RuntimeException e) { out.println("THROW\tremovePaths"); continue; }
                    dump(out, "connected", g, full);
                    final SeqGraph sg = g.toSequenceGraph();
                    sg.cleanNonRefPaths();
                    dump(out, "seq", sg, full);
                    sg.zipLinearChains();
                    sg.removeSingletonOrphanVertices();
                    sg.removeVerticesNotConnectedToRefRegardlessOfEdgeDirection();
                    dump(out, "zipped", sg, full);
                    try { sg.simplifyGraph(); } catch (RuntimeException e) { out.println("THROW\tsimplify"); continue; }
                    dump(out, "simplified", sg, true);
                    if (sg.getReferenceSourceVertex() == null || sg.getReferenceSinkVertex() == null) { out.println("JUSTREF"); continue; }
                    try { sg.removePathsNotConnectedToRef(); sg.simplifyGraph(); } catch (RuntimeException e) { out.println("THROW\tsimplify2"); continue; }
                    if (sg.vertexSet().size() == 1) { final SeqVertex complete = sg.vertexSet().iterator().next(); final SeqVertex dummy = new SeqVertex(""); sg.addVertex(dummy); sg.addEdge(complete, dummy, new BaseEdge(true, 0)); }
                    dump(out, "final", sg, true);
                    List<KBestHaplotype<SeqVertex, BaseEdge>> best;
                    try { best = new GraphBasedKBestHaplotypeFinder<>(sg, sg.getReferenceSourceVertex(), sg.getReferenceSinkVertex()).findBestHaplotypes(8); }
                    catch (RuntimeException e) { out.println("THROW\tkbest"); continue; }
                    for (KBestHaplotype<SeqVertex, BaseEdge> kb : best) {
                        Cigar c = CigarUtils.calculateCigar(ref, kb.getBases(), aligner, SmithWatermanAlignmentConstants.NEW_SW_PARAMETERS, SWOverhangStrategy.SOFTCLIP);
                        Cigar ci = CigarUtils.calculateCigar(ref, kb.getBases(), aligner, SmithWatermanAlignmentConstants.NEW_SW_PARAMETERS, SWOverhangStrategy.INDEL);
                        out.println("K\t" + (Double.isNaN(kb.score()) ? "NaN" : Long.toHexString(Double.doubleToLongBits(kb.score()))) + "\t" + (c == null ? "null" : c.isEmpty() ? "*" : c.toString())
                                + "\t" + (ci == null ? "null" : ci.isEmpty() ? "*" : ci.toString()) + "\t" + new String(kb.getBases()));
                    }
                    }
                }
                caseNo++;
            }
        }
    }
}

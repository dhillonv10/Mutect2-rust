package org.broadinstitute.hellbender.tools.walkers.mutect;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AssemblyResultSet;
import org.broadinstitute.hellbender.utils.genotyper.AlleleLikelihoods;
import org.broadinstitute.hellbender.utils.genotyper.LikelihoodMatrix;
import org.broadinstitute.hellbender.utils.genotyper.SampleList;
import org.broadinstitute.hellbender.utils.haplotype.Haplotype;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.ReadUtils;
import org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter;
import htsjdk.samtools.SAMUtils;

import java.io.*;
import java.util.*;

public final class M2Dump {
    private static PrintWriter out;
    private static int regionIdx = 0;
    private static final int EVERY = Integer.parseInt(System.getenv().getOrDefault("M2DUMP_EVERY", "1"));
    private static final int MAXREADS = Integer.parseInt(System.getenv().getOrDefault("M2DUMP_MAXREADS", "1000000"));
    private static final boolean OUTONLY = System.getenv("M2DUMP_OUTONLY") != null;

    private static synchronized PrintWriter out() {
        if (out == null) {
            try {
                out = new PrintWriter(new BufferedWriter(new FileWriter(System.getenv("M2DUMP_FILE")), 1 << 20));
                Runtime.getRuntime().addShutdownHook(new Thread(() -> out.close()));
            } catch (IOException e) { throw new RuntimeException(e); }
        }
        return out;
    }

    public static StringBuilder before(final AssemblyResultSet ars, final SampleList samples, final Map<String, List<GATKRead>> reads, final SAMFileHeader header, final org.broadinstitute.hellbender.utils.SimpleInterval span, final org.broadinstitute.hellbender.utils.SimpleInterval window) {
        final int idx = regionIdx++;
        int total = 0;
        for (List<GATKRead> l : reads.values()) total += l.size();
        if (idx % EVERY != 0 || total > MAXREADS) return null;
        final StringBuilder sb = new StringBuilder();
        final List<Haplotype> haps = ars.getHaplotypeList();
        final Haplotype ref = ars.getReferenceHaplotype();
        int refIdx = -1;
        for (int i = 0; i < haps.size(); i++) if (haps.get(i) == ref) refIdx = i;
        sb.append("REGION ").append(idx).append(' ').append(header.getSequenceIndex(ars.getPaddedReferenceLoc().getContig())).append(' ')
                .append(ars.getPaddedReferenceLoc().getStart()).append(' ').append(ars.getPaddedReferenceLoc().getEnd()).append(' ')
                .append(haps.size()).append(' ').append(refIdx).append(' ').append(samples.numberOfSamples()).append('\n');
        sb.append("G ").append(span.getStart()).append(' ').append(span.getEnd()).append(' ').append(window.getStart()).append(' ').append(window.getEnd()).append('\n');
        for (final Haplotype h : haps) {
            sb.append("H ").append(h.isReference() ? 1 : 0).append(' ')
                    .append(h.getGenomeLocation() == null ? "-1 -1" : h.getGenomeLocation().getStart() + " " + h.getGenomeLocation().getEnd()).append(' ')
                    .append(h.getAlignmentStartHapwrtRef()).append(' ').append(h.getCigar() == null ? "*" : h.getCigar().toString()).append(' ')
                    .append(Long.toHexString(Double.doubleToRawLongBits(h.getScore()))).append(' ')
                    .append(new String(h.getBases())).append('\n');
        }
        for (int s = 0; s < samples.numberOfSamples(); s++) {
            final List<GATKRead> l = reads.get(samples.getSample(s));
            sb.append("S ").append(s).append(' ').append(samples.getSample(s)).append(' ').append(l.size()).append('\n');
            if (OUTONLY) continue;
            for (final GATKRead r : l) {
                final SAMRecord rec = ((SAMRecordToGATKReadAdapter) r).getEncapsulatedSamRecord();
                sb.append("R ").append(rec.getReadName()).append(' ').append(rec.getFlags()).append(' ').append(rec.getReferenceIndex()).append(' ')
                        .append(rec.getAlignmentStart()).append(' ').append(rec.getMappingQuality()).append(' ').append(rec.getCigarString()).append(' ')
                        .append(rec.getMateReferenceIndex()).append(' ').append(rec.getMateAlignmentStart()).append(' ').append(rec.getInferredInsertSize()).append(' ')
                        .append(rec.getReadString()).append(' ').append(rec.getBaseQualityString()).append(' ');
                if (ReadUtils.hasBaseIndelQualities(r)) {
                    sb.append(SAMUtils.phredToFastq(ReadUtils.getBaseInsertionQualities(r))).append(' ').append(SAMUtils.phredToFastq(ReadUtils.getBaseDeletionQualities(r)));
                } else {
                    sb.append("* *");
                }
                sb.append('\n');
            }
        }
        return sb;
    }

    public static List<List<GATKRead>> survivors(final AlleleLikelihoods<GATKRead, Haplotype> lk) {
        final List<List<GATKRead>> res = new ArrayList<>();
        for (int s = 0; s < lk.numberOfSamples(); s++) res.add(new ArrayList<>(lk.sampleEvidence(s)));
        return res;
    }

    public static void after(final StringBuilder sb, final Map<String, List<GATKRead>> reads, final SampleList samples,
                             final List<List<GATKRead>> survivors, final AlleleLikelihoods<GATKRead, Haplotype> lk) {
        if (sb == null) return;
        for (int s = 0; s < samples.numberOfSamples(); s++) {
            final IdentityHashMap<GATKRead, Integer> index = new IdentityHashMap<>();
            final List<GATKRead> l = reads.get(samples.getSample(s));
            for (int i = 0; i < l.size(); i++) index.put(l.get(i), i);
            final LikelihoodMatrix<GATKRead, Haplotype> m = lk.sampleMatrix(s);
            final List<GATKRead> ev = lk.sampleEvidence(s);
            sb.append("OUT ").append(s).append(' ').append(ev.size()).append('\n');
            for (int r = 0; r < ev.size(); r++) {
                final SAMRecord rec = ((SAMRecordToGATKReadAdapter) ev.get(r)).getEncapsulatedSamRecord();
                sb.append("O ").append(index.get(survivors.get(s).get(r))).append(' ').append(rec.getAlignmentStart()).append(' ')
                        .append(rec.getCigarString()).append(' ').append(rec.getFlags());
                for (int a = 0; a < m.numberOfAlleles(); a++) {
                    sb.append(' ').append(Long.toHexString(Double.doubleToRawLongBits(m.get(a, r))));
                }
                sb.append('\n');
            }
            sb.append("F ").append(s);
            for (final GATKRead f : lk.filteredSampleEvidence(s)) sb.append(' ').append(index.get(f));
            sb.append('\n');
        }
        sb.append("END\n");
        out().print(sb);
    }
}

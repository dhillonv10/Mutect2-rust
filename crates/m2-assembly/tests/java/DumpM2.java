import htsjdk.samtools.*;
import htsjdk.samtools.reference.ReferenceSequenceFile;
import org.broadinstitute.barclay.argparser.*;
import org.broadinstitute.hellbender.cmdline.programgroups.ShortVariantDiscoveryProgramGroup;
import org.broadinstitute.hellbender.engine.*;
import org.broadinstitute.hellbender.engine.filters.ReadFilter;
import org.broadinstitute.hellbender.tools.walkers.annotator.*;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.*;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.ReadThreadingAssembler;
import org.broadinstitute.hellbender.tools.walkers.mutect.*;
import org.broadinstitute.hellbender.transformers.ReadTransformer;
import org.broadinstitute.hellbender.utils.downsampling.*;
import org.broadinstitute.hellbender.utils.genotyper.*;
import org.broadinstitute.hellbender.utils.haplotype.*;
import org.broadinstitute.hellbender.utils.read.*;
import org.broadinstitute.hellbender.utils.reference.ReferenceUtils;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAligner;
import java.io.*;
import java.lang.reflect.*;
import java.util.*;

@CommandLineProgramProperties(summary = "dump", oneLineSummary = "dump", programGroup = ShortVariantDiscoveryProgramGroup.class)
public final class DumpM2 extends AssemblyRegionWalker {
    @ArgumentCollection protected M2ArgumentCollection MTAC = new M2ArgumentCollection();
    @Argument(fullName = "dump") public String dumpPath;
    @Argument(fullName = "dump-input", optional = true) public String dumpInputPath = null;
    @Argument(fullName = "verbose-reads", optional = true) public boolean verbose = false;
    private Mutect2Engine m2Engine;
    private PrintWriter out, inOut;
    private SAMFileHeader header; private org.broadinstitute.hellbender.utils.genotyper.SampleList samplesList; private ReferenceSequenceFile referenceReader;
    private ReadThreadingAssembler assemblyEngine; private SmithWatermanAligner aligner; private AssemblyRegionTrimmer trimmer;
    private Method removeUnmarkedDuplicates, removeReadStubs;

    @Override public boolean useVariantAnnotations() { return true; }
    @Override public List<ReadFilter> getDefaultReadFilters() { return Mutect2Engine.makeStandardMutect2ReadFilters(); }
    @Override public ReadTransformer makePostReadFilterTransformer() {
        return super.makePostReadFilterTransformer().andThen(Mutect2Engine.makeStandardMutect2PostFilterReadTransformer(referenceArguments.getReferencePath(), !MTAC.dontClipITRArtifacts));
    }
    @Override public List<Class<? extends Annotation>> getDefaultVariantAnnotationGroups() { return Mutect2Engine.getStandardMutect2AnnotationGroups(); }
    @Override protected ReadsDownsampler createDownsampler() {
        return new MutectDownsampler(assemblyRegionArgs.maxReadsPerAlignmentStart, MTAC.maxSuspiciousReadsPerAlignmentStart, MTAC.downsamplingStride);
    }
    @Override public boolean shouldTrackPileupsForAssemblyRegions() { return MTAC.pileupDetectionArgs.usePileupDetection; }
    @Override public AssemblyRegionEvaluator assemblyRegionEvaluator() { return m2Engine; }

    private Object field(String name) throws Exception { Field f = Mutect2Engine.class.getDeclaredField(name); f.setAccessible(true); return f.get(m2Engine); }

    @Override public void onTraversalStart() {
        try {
            VariantAnnotatorEngine annotatorEngine = new VariantAnnotatorEngine(makeVariantAnnotations(), null, Collections.emptyList(), false, false);
            m2Engine = new Mutect2Engine(MTAC, assemblyRegionArgs, false, false, getHeaderForReads(), getBestAvailableSequenceDictionary(), referenceArguments.getReferenceSpecifier(), annotatorEngine);
            header = getHeaderForReads();
            samplesList = (org.broadinstitute.hellbender.utils.genotyper.SampleList) field("samplesList");
            referenceReader = (ReferenceSequenceFile) field("referenceReader");
            assemblyEngine = (ReadThreadingAssembler) field("assemblyEngine");
            aligner = (SmithWatermanAligner) field("aligner");
            trimmer = (AssemblyRegionTrimmer) field("trimmer");
            removeUnmarkedDuplicates = Mutect2Engine.class.getDeclaredMethod("removeUnmarkedDuplicates", AssemblyRegion.class); removeUnmarkedDuplicates.setAccessible(true);
            removeReadStubs = Mutect2Engine.class.getDeclaredMethod("removeReadStubs", AssemblyRegion.class); removeReadStubs.setAccessible(true);
            out = new PrintWriter(new BufferedWriter(new FileWriter(dumpPath), 1 << 20));
            if (dumpInputPath != null) inOut = new PrintWriter(new BufferedWriter(new FileWriter(dumpInputPath), 1 << 20));
        } catch (Exception e) { throw new RuntimeException(e); }
    }

    static String q33(byte[] q) { if (q == null) return "*"; if (q.length == 0) return "*"; char[] c = new char[q.length]; for (int i = 0; i < q.length; i++) c[i] = (char) (q[i] + 33); return new String(c); }
    static long fnv(long h, byte[] b) { for (byte x : b) { h ^= (x & 0xff); h *= 0x100000001b3L; } h ^= 0xff; h *= 0x100000001b3L; return h; }
    static long fnv(long h, String s) { return fnv(h, s.getBytes()); }
    private String readLine(GATKRead r, boolean full) {
        SAMRecord s = r.convertToSAMRecord(header);
        StringBuilder sb = new StringBuilder();
        sb.append(r.getName()).append('\t').append(s.getFlags()).append('\t').append(s.getAlignmentStart()).append('\t').append(r.getCigar().isEmpty() ? "*" : r.getCigar().toString());
        if (full) {
            sb.append('\t').append(r.getMappingQuality()).append('\t').append(s.getMateReferenceIndex()).append('\t').append(s.getMateAlignmentStart()).append('\t').append(s.getInferredInsertSize())
              .append('\t').append(ReadUtils.getSampleName(r, header)).append('\t').append(r.getLength() == 0 ? "*" : r.getBasesString()).append('\t').append(q33(r.getBaseQualities()));
            sb.append('\t').append(ReadUtils.hasBaseIndelQualities(r) ? q33(ReadUtils.getBaseInsertionQualities(r)) : "-");
            sb.append('\t').append(ReadUtils.hasBaseIndelQualities(r) ? q33(ReadUtils.getBaseDeletionQualities(r)) : "-");
            sb.append('\t').append(s.getReferenceIndex());
        }
        return sb.toString();
    }
    private long digest(List<GATKRead> reads) {
        long h = 0xcbf29ce484222325L;
        for (GATKRead r : reads) {
            h = fnv(h, readLine(r, false)); h = fnv(h, r.getBases()); h = fnv(h, r.getBaseQualities());
            if (ReadUtils.hasBaseIndelQualities(r)) { h = fnv(h, ReadUtils.getBaseInsertionQualities(r)); h = fnv(h, ReadUtils.getBaseDeletionQualities(r)); }
        }
        return h;
    }
    private void dumpReads(String tag, List<GATKRead> reads) {
        out.println(tag + "\t" + reads.size() + "\t" + Long.toHexString(digest(reads)));
        if (verbose) for (GATKRead r : reads) out.println(tag.charAt(0) + "R\t" + readLine(r, false));
    }
    private void dumpHaps(String tag, List<Haplotype> haps) {
        for (Haplotype h : haps) out.println(tag + "\t" + (h.isReference() ? 1 : 0) + "\t" + h.getAlignmentStartHapwrtRef() + "\t" + h.getGenomeLocation().getStart() + "-" + h.getGenomeLocation().getEnd()
                + "\t" + h.getCigar() + "\t" + (Double.isNaN(h.getScore()) ? "NaN" : Long.toHexString(Double.doubleToLongBits(h.getScore()))) + "\t" + h.getKmerSize() + "\t" + h.getBaseString());
    }

    @Override public void apply(final AssemblyRegion region, final ReferenceContext referenceContext, final FeatureContext featureContext) {
        try {
            if (inOut != null && region.isActive()) {
                inOut.println("REGION\t" + region.getContig() + "\t" + region.getStart() + "\t" + region.getEnd() + "\t" + region.getPaddedSpan().getStart() + "\t" + region.getPaddedSpan().getEnd() + "\t" + region.getReads().size());
                for (GATKRead r : region.getReads()) inOut.println(readLine(r, true));
            }
            AssemblyBasedCallerUtils.cleanOverlappingReadPairs(region.getReads(), samplesList, header, false, OptionalInt.of(MTAC.pcrSnvQual / 2), OptionalInt.of(MTAC.pcrIndelQual / 2));
            if (!region.isActive()) return;
            out.println("REGION\t" + region.getContig() + "\t" + region.getStart() + "\t" + region.getEnd() + "\t" + region.getPaddedSpan().getStart() + "\t" + region.getPaddedSpan().getEnd());
            dumpReads("INPUT", region.getReads());
            if (region.size() == 0) { out.println("RESULT\tNOCALL_EMPTY"); return; }
            removeUnmarkedDuplicates.invoke(m2Engine, region);
            dumpReads("DEDUP", region.getReads());
            final AssemblyResultSet untrimmed = AssemblyBasedCallerUtils.assembleReads(region, MTAC, header, samplesList, logger, referenceReader, assemblyEngine, aligner, false, MTAC.fbargs, false);
            final SortedSet<Event> events = untrimmed.getVariationEvents(MTAC.maxMnpDistance);
            dumpReads("FINALIZED", region.getReads());
            out.println("PADREF\t" + untrimmed.getPaddedReferenceLoc().getStart() + "\t" + untrimmed.getPaddedReferenceLoc().getEnd());
            dumpHaps("UH", untrimmed.getHaplotypeList());
            for (Event e : events) out.println("EV\t" + e.getStart() + "\t" + e.refAllele().getBaseString() + "\t" + e.altAllele().getBaseString());
            final AssemblyRegionTrimmer.Result trimmingResult = trimmer.trim(region, events, referenceContext);
            if (!trimmingResult.isVariationPresent()) { out.println("RESULT\tNOCALL_TRIM"); return; }
            final AssemblyResultSet ar = untrimmed.trimTo(trimmingResult.getVariantRegion());
            if (!ar.isVariationPresent()) { out.println("RESULT\tNOCALL_NOVAR"); return; }
            final AssemblyRegion rg = ar.getRegionForGenotyping();
            removeReadStubs.invoke(m2Engine, rg);
            out.println("RESULT\tOK");
            out.println("GSPAN\t" + rg.getSpan().getStart() + "\t" + rg.getSpan().getEnd() + "\t" + rg.getPaddedSpan().getStart() + "\t" + rg.getPaddedSpan().getEnd());
            dumpHaps("H", ar.getHaplotypeList());
            dumpReads("GREADS", rg.getReads());
        } catch (InvocationTargetException | IllegalAccessException e) { throw new RuntimeException(e); }
    }
    @Override public void closeTool() { if (out != null) out.close(); if (inOut != null) inOut.close(); if (m2Engine != null) m2Engine.close(); }
    public static void main(String[] args) { System.exit(new DumpM2().instanceMain(args) == null ? 1 : 0); }
}

package org.broadinstitute.hellbender.tools.walkers.mutect;

import org.broadinstitute.barclay.argparser.*;
import org.broadinstitute.hellbender.cmdline.programgroups.ShortVariantDiscoveryProgramGroup;
import org.broadinstitute.hellbender.engine.*;
import org.broadinstitute.hellbender.engine.filters.ReadFilter;
import org.broadinstitute.hellbender.tools.walkers.annotator.*;
import org.broadinstitute.hellbender.transformers.ReadTransformer;
import org.broadinstitute.hellbender.utils.downsampling.*;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import htsjdk.samtools.SAMUtils;
import java.io.*;
import java.util.*;

@CommandLineProgramProperties(summary = "dump", oneLineSummary = "dump", programGroup = ShortVariantDiscoveryProgramGroup.class)
public final class DumpM2Regions extends AssemblyRegionWalker {
    @ArgumentCollection protected M2ArgumentCollection MTAC = new M2ArgumentCollection();
    @Argument(fullName = "dump") public String dump;
    @Argument(fullName = "pre", optional = true) public boolean pre = false;
    private Mutect2Engine m2Engine;
    private PrintStream out;
    @Override public boolean useVariantAnnotations() { return true; }
    @Override public List<ReadFilter> getDefaultReadFilters() { return Mutect2Engine.makeStandardMutect2ReadFilters(); }
    @Override public ReadTransformer makePostReadFilterTransformer() {
        return super.makePostReadFilterTransformer().andThen(Mutect2Engine.makeStandardMutect2PostFilterReadTransformer(referenceArguments.getReferencePath(), !MTAC.dontClipITRArtifacts));
    }
    @Override public List<Class<? extends Annotation>> getDefaultVariantAnnotationGroups() { return Mutect2Engine.getStandardMutect2AnnotationGroups(); }
    @Override protected ReadsDownsampler createDownsampler() {
        return new MutectDownsampler(assemblyRegionArgs.maxReadsPerAlignmentStart, MTAC.maxSuspiciousReadsPerAlignmentStart, MTAC.downsamplingStride);
    }
    @Override public AssemblyRegionEvaluator assemblyRegionEvaluator() { return m2Engine; }
    @Override public boolean shouldTrackPileupsForAssemblyRegions() { return MTAC.pileupDetectionArgs.usePileupDetection; }
    @Override public void onTraversalStart() {
        VariantAnnotatorEngine annotatorEngine = new VariantAnnotatorEngine(makeVariantAnnotations(), null, Collections.emptyList(), false, false);
        m2Engine = new Mutect2Engine(MTAC, assemblyRegionArgs, createOutputBamIndex, createOutputBamMD5, getHeaderForReads(),
                getBestAvailableSequenceDictionary(), referenceArguments.getReferenceSpecifier(), annotatorEngine);
        try { out = new PrintStream(new BufferedOutputStream(new FileOutputStream(dump), 1 << 20)); } catch (IOException e) { throw new RuntimeException(e); }
    }
    private void dumpReads(String tag, AssemblyRegion region, List<GATKRead> reads) {
        out.println(tag + "\t" + region.getContig() + "\t" + region.getStart() + "\t" + region.getEnd() + "\t" + region.isActive() + "\t" + reads.size());
        for (GATKRead r : reads) {
            String bi = r.getAttributeAsString("BI"); String bd = r.getAttributeAsString("BD");
            out.println(r.getName() + "\t" + r.convertToSAMRecord(getHeaderForReads()).getFlags() + "\t" + r.getStart() + "\t" + r.getCigar() + "\t" + SAMUtils.phredToFastq(r.getBaseQualities())
                    + "\t" + (bi == null ? "*" : bi) + "\t" + (bd == null ? "*" : bd));
        }
    }
    @Override public void apply(final AssemblyRegion region, final ReferenceContext referenceContext, final FeatureContext featureContext) {
        final List<GATKRead> orig = region.getReads();
        if (pre) dumpReads("P", region, orig);
        m2Engine.callRegion(region, referenceContext, featureContext);
        dumpReads("R", region, orig);
    }
    @Override public Object onTraversalSuccess() { out.close(); m2Engine.writeExtraOutputs(new File(dump + ".stats")); return "SUCCESS"; }
    @Override public void closeTool() { if (m2Engine != null) m2Engine.close(); }
    public static void main(String[] args) { Object r = new DumpM2Regions().instanceMain(args); System.err.println("RESULT " + r); }
}

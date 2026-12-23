import htsjdk.samtools.*;
import org.broadinstitute.hellbender.utils.read.*;
import org.broadinstitute.hellbender.utils.clipping.ReadClipper;
import org.broadinstitute.hellbender.utils.haplotype.*;
import org.broadinstitute.hellbender.utils.SimpleInterval;
public class T {
    static Cigar c(String s) { return TextCigarCodec.decode(s); }
    static String r(CigarBuilder.Result r) { return r.getCigar() + " " + r.getLeadingDeletionBasesRemoved() + " " + r.getTrailingDeletionBasesRemoved(); }
    static String rd(GATKRead g) { return g.getFlags()+" "+g.getAssignedStart() + " " + g.getStart() + " " + g.getEnd() + " " + g.getCigar() + " " + g.getBasesString() + " " + new String(SAMUtils.phredToFastq(g.getBaseQualities())) + " mq" + g.getMappingQuality() + " BI=" + g.getAttributeAsString("BI") + " BD=" + g.getAttributeAsString("BD"); }
    public static void main(String[] a) {
        System.out.println("1 " + r(new CigarBuilder().addAll(c("3S2D10I7D10M")).makeAndRecordDeletionsRemovedResult()));
        System.out.println("2 " + r(new CigarBuilder().addAll(c("10M1I10D5M3D2I4S")).makeAndRecordDeletionsRemovedResult()));
        System.out.println("3 " + r(new CigarBuilder(false).addAll(c("2D5M5M0I3D")).makeAndRecordDeletionsRemovedResult()));
        System.out.println("4 " + r(AlignmentUtils.leftAlignIndels(c("2S2M2I"), "GGAA".getBytes(), "TTAAAA".getBytes(), 2)));
        System.out.println("5 " + r(AlignmentUtils.leftAlignIndels(c("7M2D4M"), "GTATATATATGCC".getBytes(), "GTATATATGCC".getBytes(), 0)));
        System.out.println("5b " + r(AlignmentUtils.leftAlignIndels(c("3M2I3M1D3M"), "ACACGTTTAC".getBytes(), "ACACACGTTAC".getBytes(), 0)));
        System.out.println("6 " + new String(AlignmentUtils.getBasesCoveringRefInterval(0, 3, "ACTTGT".getBytes(), 0, c("2I4M"))));
        System.out.println("7 " + AlignmentUtils.applyCigarToCigar(c("1M2D3M"), c("2M1I3M")) + " " + AlignmentUtils.applyCigarToCigar(c("3M1I2M"), c("2M1D3M")) + " " + AlignmentUtils.applyCigarToCigar(c("1M1I3M"), c("5M")) + " " + AlignmentUtils.applyCigarToCigar(c("3M"), c("2M3D1M")));
        System.out.println("8 " + r(AlignmentUtils.trimCigarByReference(c("10M2D5M3I10M"), 10, 18)) + " / " + r(AlignmentUtils.trimCigarByBases(c("10M2D5M3I10M"), 15, 17)));
        System.out.println("9 " + ReadUtils.getReadIndexForReferenceCoordinate(100, c("5M3D5M"), 106) + " " + ReadUtils.getReadIndexForReferenceCoordinate(100, c("5M3D5M"), 110) + " " + ReadUtils.getReadIndexForReferenceCoordinate(100, c("5M3D5M"), 113));
        SAMFileHeader h = new SAMFileHeader(); h.addSequence(new SAMSequenceRecord("1", 10000));
        SAMRecord s = new SAMRecord(h); s.setReadName("x"); s.setFlags(99); s.setReferenceIndex(0); s.setAlignmentStart(100); s.setMappingQuality(60); s.setCigarString("3S5M2D4M1I3M2S");
        s.setReadBases("AAACCCCCGGGGTTTTAA".getBytes()); s.setBaseQualities(SAMUtils.fastqToPhred("##!5555555555555!#")); s.setMateReferenceIndex(0); s.setMateAlignmentStart(105); s.setInferredInsertSize(12); s.setAttribute("BD", "ABCDEFGHIJKLMNOPQR");
        GATKRead g = new SAMRecordToGATKReadAdapter(s);
        System.out.println("10 " + rd(ReadClipper.hardClipToRegion(g, 103, 108)));
        System.out.println("11 " + rd(ReadClipper.hardClipToRegion(g, 105, 106)));
        System.out.println("12 " + rd(ReadClipper.hardClipToRegion(g, 200, 300)));
        System.out.println("13 " + rd(ReadClipper.hardClipLowQualEnds(g, (byte) 2)));
        System.out.println("14 " + rd(ReadClipper.revertSoftClippedBases(g)));
        System.out.println("15 " + rd(ReadClipper.hardClipAdaptorSequence(g)) + " ab=" + g.getAdaptorBoundary());
        System.out.println("16 " + rd(ReadClipper.hardClipSoftClippedBases(g)));
        s.setAlignmentStart(2); g = new SAMRecordToGATKReadAdapter(s);
        System.out.println("17 " + rd(ReadClipper.revertSoftClippedBases(g)));
        Haplotype hap = new Haplotype("ACGTTTACGGA".getBytes(), false, 0, c("4M2I3M2D2M"));
        byte[] ref = "ACCTACGTTGG".getBytes();
        hap.setGenomeLocation(new SimpleInterval("1", 1000, 1010));
        System.out.println("18 " + EventMap.fromHaplotype(hap, ref, 1) + " " + EventMap.fromHaplotype(hap, ref, 0));
        Haplotype t = hap.trim(new SimpleInterval("1", 1002, 1009));
        System.out.println("19 " + t.getBaseString() + " " + t.getCigar() + " " + t.getAlignmentStartHapwrtRef() + " null=" + (hap.trim(new SimpleInterval("1", 1002, 1008)) == null) + " hash=" + hap.hashCode());
    }
}

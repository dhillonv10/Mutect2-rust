import htsjdk.samtools.*;
import htsjdk.samtools.reference.ReferenceSequence;
import org.broadinstitute.hellbender.utils.fasta.CachingIndexedFastaSequenceFile;
import java.io.*;
import java.nio.file.Paths;
import java.util.*;

public class Gen2 {
    static String q33(byte[] q) { StringBuilder sb = new StringBuilder(); for (byte b : q) sb.append((char) (b + 33)); return sb.toString(); }
    public static void main(String[] a) throws Exception {
        Random rng = new Random(11);
        try (PrintStream out = new PrintStream(new FileOutputStream(a[0] + "/reference_expected.tsv"))) {
            for (String fa : new String[]{a[0] + "/tiny.fasta", "/home/user/data/human_g1k_v37.20.21.fasta"}) {
                boolean tiny = fa.endsWith("tiny.fasta");
                try (CachingIndexedFastaSequenceFile f = new CachingIndexedFastaSequenceFile(Paths.get(fa))) {
                    SAMSequenceDictionary d = f.getSequenceDictionary();
                    for (SAMSequenceRecord s : d.getSequences()) out.println("DICT\t" + (tiny ? "tiny" : "b37") + "\t" + s.getSequenceName() + "\t" + s.getSequenceLength());
                    for (int i = 0; i < (tiny ? 60 : 40); i++) {
                        SAMSequenceRecord s = d.getSequence(rng.nextInt(d.size()));
                        int len = s.getSequenceLength();
                        int start = 1 + rng.nextInt(len), end = Math.min(len, start + rng.nextInt(tiny ? 120 : 70));
                        if (i == 0) { start = 1; end = tiny ? len : 50; }
                        if (i == 1) { start = len - 30; end = len; }
                        if (i == 2 && !tiny) { start = 60000; end = 60050; }
                        if (i == 3 && !tiny) { start = 26319560; end = 26319620; }
                        ReferenceSequence rs = f.getSubsequenceAt(s.getSequenceName(), start, end);
                        out.println("SEQ\t" + (tiny ? "tiny" : "b37") + "\t" + s.getSequenceName() + "\t" + start + "\t" + end + "\t" + new String(rs.getBases()));
                    }
                }
            }
        }
        try (PrintStream out = new PrintStream(new FileOutputStream(a[0] + "/bam_expected.tsv"));
             SamReader r = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(new File("/home/user/data/tumor_1.bam"))) {
            for (SAMReadGroupRecord rg : r.getFileHeader().getReadGroups()) out.println("RG\t" + rg.getId() + "\t" + rg.getSample());
            int idx = 0, plain = 0, odd = 0;
            for (SAMRecord s : r) {
                boolean interesting = !s.getCigarString().matches("\\d+M") || s.getReadUnmappedFlag() || (s.getReadPairedFlag() && s.getMateUnmappedFlag()) || s.getMateReferenceIndex() != s.getReferenceIndex() || s.getSupplementaryAlignmentFlag() || s.isSecondaryAlignment();
                if ((interesting && odd < 250) || (!interesting && plain < 50)) {
                    if (interesting) odd++; else plain++;
                    String bi = s.getStringAttribute("BI"), bd = s.getStringAttribute("BD");
                    SAMReadGroupRecord rg = s.getReadGroup();
                    out.println("REC\t" + idx + "\t" + s.getReadName() + "\t" + s.getFlags() + "|" + s.getReferenceIndex() + "|" + s.getAlignmentStart() + "|" + s.getMappingQuality() + "|" + (s.getCigar().isEmpty() ? "*" : s.getCigarString()) + "|" + new String(s.getReadBases()) + "|" + q33(s.getBaseQualities())
                            + "|" + s.getMateReferenceIndex() + "|" + s.getMateAlignmentStart() + "|" + s.getInferredInsertSize() + "|" + (bi == null ? "~" : bi) + "|" + (bd == null ? "~" : bd) + "\t" + (rg == null ? "~" : rg.getId()) + "\t" + (rg == null ? "~" : rg.getSample()));
                }
                idx++;
                if (odd >= 250 && plain >= 50 || idx > 400000) break;
            }
        }
    }
}

Ground-truth tooling for m2-genotype (everything here runs the real GATK 4.6.1.0 jar).

1. Region dumps (inputs of SomaticGenotypingEngine.callMutations)
   M2Dump.java + Mutect2Engine.patch: the m2-likelihood dump hook extended by one "G" line per region:
       G <genotypingSpan.start> <genotypingSpan.end> <referenceContext.window.start> <window.end>
   (REGION/H/S/R/OUT/O/F/END lines as documented in crates/m2-likelihood; the O lines hold the natural-log
   read x haplotype matrix after changeEvidence, i.e. exactly what callMutations receives.)
   Setup (W = work dir):
       cp $GATK_SRC/.../tools/walkers/mutect/Mutect2Engine.java $W/javasrc/ && (cd $W/javasrc && patch < Mutect2Engine.patch)
       cp M2Dump.java $W/javasrc/ && javac -nowarn -cp $JAR -d $W/classes $W/javasrc/*.java
   run_dump.sh <i> <tag> <tn|to> [Mutect2 args]   DREAM pair i, tumor-normal or tumor-only -> dump_<i>_<tag>.txt, out_<i>_<tag>.vcf
   run_generic.sh <tag> <Mutect2 args>            anything else (multi-sample, PoN, non-default arguments)
   Rust side: cargo run --release -p m2-genotype --example dump_to_vcf -- --dump D --reference R --out O [...]
   The checked-in *.dump.txt files are subsets written by `dump_to_vcf --subset-out` (they carry an extra
   "X <start> <bases>" line with the reference bases each region needs); *.expected.vcf are the records of
   those regions, verified to be lines of GATK's own output VCF.

2. Unit fixtures (../genogen.txt)
   GenoGen.java, GenoGenHC.java:
       javac -nowarn -cp $JAR -d classes GenoGen.java GenoGenHC.java
       java -cp classes:$JAR org.broadinstitute.hellbender.tools.walkers.mutect.GenoGen genogen.txt [scale]
   Line types: FMT (VCFEncoder.formatVCFDouble), TRIM (GATKVariantContextUtils.trimAlleles), STR
   (getNumTandemRepeatUnits), GAF (SomaticGenotypingEngine.getGermlineAltAlleleFrequencies), PHASE
   (AssemblyBasedCallerUtils.constructPhaseSetMapping), MERGE/HAP/RES (getVariantsFromActiveHaplotypes +
   makeMergedVariantContext + createAlleleMapper on random haplotypes).

# m2-core notes

Foundational read / cigar / haplotype utilities ported from GATK 4.6.1.0 (+ htsjdk 4.1.3 semantics).
`src/types.rs` is the frozen base-type file and was not touched.

## Conventions that callers must know

* **Errors = panics.** Wherever the Java code throws (`Utils.validate*`, `IllegalArgumentException`,
  `GATKException`, an NPE, array index errors) the port panics with a similar message; in GATK such an exception
  aborts the run, so it cannot happen on data GATK processes successfully. The differential test checks that Rust
  panics exactly when Java throws. `CigarBuilder::try_make` is the one non-panicking alternative.
* **Assigned vs. GATKRead positions.** `Read::start`, `Read::tid`, `Read::mate_start` hold the *assigned* values
  (`SAMRecord.getAlignmentStart()`), while `GATKRead.getStart()/getEnd()/getUnclippedStart()/getMateStart()` return 0
  for unmapped reads/mates. Use `read_utils::{is_unmapped, mate_is_unmapped, get_start, get_end, get_unclipped_start,
  get_unclipped_end, get_mate_start}` when porting code that calls the GATKRead accessors.
  `is_unmapped` = flag 0x4 **or** `tid < 0` **or** `start == 0` (as `SAMRecordToGATKReadAdapter.isUnmapped`).
* **Empty read** (`read_utils::empty_read`, result of clipping everything): UNMAPPED flag set, `mapq = 0`, empty
  cigar/bases/quals, `base_ins_quals`/`base_del_quals` = `None`; name, tid, **start (assigned)**, mate fields, tlen,
  sample, read_group, id unchanged. Test with `read.is_empty()`.
* "Returns the same read" in Java = returns a clone here.

## Public API by module

### `cigar` — `CigarBuilder.java`, `CigarUtils.java`, htsjdk `Cigar.isValid`
* `CigarBuilder::new(remove_deletions_at_ends)`, `default()` (= true), `add(elem) -> &mut Self`, `add_all(iter)`,
  `make()` (= Java `make(false)`), `make_allow_empty(bool)`, `try_make(bool) -> Result<Cigar, &'static str>`,
  `leading_deletion_bases_removed()`, `trailing_deletion_bases_removed()`,
  `make_and_record_deletions_removed_result() -> CigarBuilderResult { cigar, leading_deletion_bases_removed, trailing_deletion_bases_removed }`.
  Exact Java merging / deletion-shifting / end-deletion removal / section validation, including the quirk that
  `lastOperator` stays `I` after a D is shifted left of an I.
* `Tail { Left, Right }`
* `invert_cigar`, `count_ref_bases_and_clips(elems, start_idx, end_idx)`, `count_ref_bases_and_soft_clips`,
  `remove_clips_and_padding`, `contains_n_operator`, `is_valid` (htsjdk), `is_good`, `count_unclipped_read_bases`,
  `count_clipped_bases_tail_op(cigar, tail, op)`, `count_clipped_bases_tail(cigar, tail)`,
  `count_clipped_bases_op(cigar, op)`, `count_clipped_bases(cigar)`, `count_aligned_bases`, `revert_soft_clips`,
  `clip_cigar(cigar, start, stop_exclusive, S|H)`, `alignment_start_shift(cigar, num_clipped)`,
  `compute_associated_dist_on_read(cigar, start, ref_dist, backward)`, `convert_terminal_insertion_to_soft_clip`.
* NOT here: `CigarUtils.calculateCigar` / `isSWFailure` (need Smith-Waterman; to be ported by the assembly crate on
  top of `alignment::trim_cigar_by_bases` + `alignment::left_align_indels`).

### `alignment` — `AlignmentUtils.java`, `IndexRange.java`
* `IndexRange` (`new`, `shift*`, `get_start`, `get_end`, `size`; panics on invalid ranges like Java).
* `create_read_aligned_to_ref(read, haplotype, ref_haplotype, reference_start, is_informative, aligner) -> Read`
  where `aligner: FnMut(hap_bases, read_bases_without_soft_clips) -> SwAlignment { alignment_offset, cigar }` must be
  the read-to-haplotype SW with `SWOverhangStrategy.SOFTCLIP`.
* `append_clipped_elements_from_cigar_to_cigar`, `get_bases_covering_ref_interval(ref_start, ref_end, bases,
  bases_start_on_ref, cigar) -> Option<Vec<u8>>`, `get_bases_and_base_qualities_aligned_one_to_one(read) -> (bases, quals)`,
  `unclipped_read_length`, `get_mismatch_count`, `get_mismatch_count_range` (`MismatchCount`),
  `get_num_alignment_blocks`, `get_num_aligned_bases_counting_soft_clips`, `get_num_hard_clipped_bases`,
  `count_high_quality_soft_clips`, `calc_alignment_byte_array_offset`, `is_inside_deletion`,
  `read_to_alignment_byte_array`, `left_align_indels(cigar, ref, read, read_start) -> CigarBuilderResult`,
  `normalize_alleles(sequences, bounds, max_shift, trim) -> (start_shift, end_shift)`,
  `read_start_on_reference_haplotype`, `remove_trailing_deletions`, `starts_or_ends_with_insertion_or_deletion`,
  `trim_cigar_by_reference(cigar, start, end)`, `trim_cigar_by_bases(cigar, start, end)` (both `-> CigarBuilderResult`),
  `apply_cigar_to_cigar(first_to_second, second_to_third)` (the `CigarPairTransform` table as a `match`).
* Constants `GAP_CHARACTER`, `DELETION_BASE`.

### `read_utils` — `ReadUtils.java` (+ `SAMRecordToGATKReadAdapter`, `BaseUtils` bits)
* Constants: `READ_INDEX_NOT_FOUND`, `CANNOT_COMPUTE_ADAPTOR_BOUNDARY` (i32::MIN), `DEFAULT_INSERTION_DELETION_QUAL` (45),
  `UNSET_POSITION`, `MAPPING_QUALITY_UNAVAILABLE`.
* Adapter accessors: `is_unmapped`, `mate_is_unmapped`, `get_start`, `get_end`, `get_unclipped_start`,
  `get_unclipped_end`, `get_mate_start`.
* `read_has_no_assigned_position`, `get_stranded_unclipped_start`, `read_has_mapped_mate`, `read_and_mate_are_unmapped`,
  `is_non_primary`, `read_has_reasonable_mq`, `is_f1r2`, `is_f2r1`, `has_well_defined_fragment_size`,
  `get_adaptor_boundary -> i32`, `is_base_inside_adaptor(read, pos)`, `get_first_insertion_offset`,
  `get_last_insertion_offset`, `get_soft_start`, `get_soft_end`,
  `get_read_index_for_reference_coordinate(alignment_start, cigar, ref_coord) -> (i32, Option<CigarOp>)`,
  `get_read_index_for_reference_coordinate_read(read, ref_coord)` (uses the soft start),
  `get_read_base_at_reference_coordinate`, `get_read_base_quality_at_reference_coordinate`, `is_inside_read`,
  `empty_read`, `has_base_indel_qualities`, `get_base_insertion_qualities`, `get_base_deletion_qualities`,
  `get_first_aligned_base_offset`, `is_regular_base`, `is_all_regular_bases` (BaseUtils: ACGT either case **and `*`**).

### `clipping` — `ReadClipper.java`, `ClippingOp.java`, `ClippingRepresentation.java`
* `ClippingRepresentation { WriteNs, WriteQ0s, WriteNsQ0s, SoftclipBases, HardclipBases, RevertSoftclippedBases }`,
  `ClippingOp { start, stop }` with `apply`, `ReadClipper` (`new`, `with_extra_bases`, `add_op`, `clip_read`,
  `clip_by_reference_coordinates`).
* Entry points (all `(&Read, ..) -> Read`): `hard_clip_to_region(read, ref_start, ref_stop)`,
  `hard_clip_by_reference_coordinates_left_tail(read, ref_stop)`, `hard_clip_by_reference_coordinates_right_tail(read, ref_start)`,
  `hard_clip_by_reference_coordinates`, `soft_clip_by_reference_coordinates`,
  `hard_clip_both_ends_by_reference_coordinates(read, left, right)`, `soft_clip_both_ends_by_reference_coordinates`,
  `clip_low_qual_ends(read, low_qual, algorithm)`, `hard_clip_low_qual_ends`, `soft_clip_low_qual_ends`,
  `hard_clip_soft_clipped_bases`, `hard_clip_soft_clipped_bases_extra(read, n)`, `hard_clip_adaptor_sequence`,
  `revert_soft_clipped_bases`, `soft_clip_to_region_including_clipped_bases`, `soft_clip_by_read_coordinates`.
* Hard clip updates cigar (`clip_cigar` with H), bases, quals, start (left clips of mapped reads only, by
  `alignment_start_shift`), and BI/BD: **if either is present both are written**, the missing one filled with Q45
  (this is what `ClippingOp.applyHardClipBases` does). Soft clip leaves bases/quals alone and never clips a read of
  length <= 2 or the last remaining base (GATK issue #2022). Revert: S -> M, start = soft start; if that is <= 0 the
  overhang is hard clipped and start = 1.

### `haplotype` — `Haplotype.java`, `Event.java`, `EventMap.java`
* `Haplotype { bases, is_ref, genome_location: Option<Loc>, event_map: Option<EventMap>, cigar: Option<Cigar>,
  alignment_start_hap_wrt_ref: i32, score: f64 (NaN default), is_collapsed, uniqueness_value, kmer_size }`;
  constructors `new(bases, is_ref)`, `with_cigar(bases, is_ref, alignment_start, cigar)`,
  `with_loc_and_cigar(bases, is_ref, loc, cigar)`, `with_loc(bases, loc)`; `set_cigar` (normalises with
  `CigarBuilder(false)` and checks the length), `get_consolidated_padded_cigar(pad)`, `trim(loc) -> Option<Haplotype>`,
  `trim_ignore_ref_state`, `insert_allele(ref, alt, pos) -> Option<Haplotype>`, `java_hash_code() -> i32`,
  `size_and_base_order(a, b)`, `get_start`, `get_end`, `len`.
  `==`: uniqueness_value + is_ref + bases (Java `equals`); `Hash`: bases only (Java `hashCode`).
  Bases are upper-cased; empty bases panic (htsjdk "null allele").
* `Event { tid, start, stop, ref_allele, alt_allele, attributes }`, `Event::new(tid, start, ref, alt)` (upper-cases
  and right-trims to the minimal representation; panics if that leaves an empty allele, as Java), `is_snp`,
  `is_indel`, `is_simple_insertion`, `is_simple_deletion`, `is_mnp`, `set_variant_attribute`, `loc`.
  `==`/`Hash`: start + ref + alt only (contig and attributes ignored, as Java).
  `haplotype_event_comparator` = `AssemblyResultSet.HAPLOTYPE_EVENT_COMPARATOR`.
* `EventMap { map: BTreeMap<i64, Event> }`: `new(events)` (same-start events merged with `make_compound_events`),
  `from_haplotype(hap, ref, ref_loc, max_mnp_distance)`, `from_haplotype_own_loc`, `get_start_positions`, `get_events`,
  `get_number_of_events`, `get_overlapping_events(loc)`, `build_event_maps_for_haplotypes(haps, ref, ref_loc, max_mnp)`,
  `get_event_start_positions(haps) -> BTreeSet<i64>`; free fns `get_events` (raw, unmerged list), `make_compound_events`,
  `would_be_symbolic_allele`.

### `reference`
* `Reference::open(fasta)` (needs `fasta.fai`), `dict() -> &SeqDict`, `get(tid, start, end) -> Vec<u8>` (1-based closed),
  `get_by_name(name, start, end) -> Option<Vec<u8>>`, `get_loc(loc)`, `contig(tid) -> io::Result<Arc<Vec<u8>>>`
  (whole contig, LRU cache of 2), `seq_dict_from_fai(path)`.
* Normalisation = `CachingIndexedFastaSequenceFile` defaults: upper case; IUPAC codes R Y M K W S B D H V -> `N`;
  any other byte -> error (GATK: `UserException.BadInput`).

### `bam_convert`
* `read_from_record(rec, sample, read_group, id) -> Read`; `ReadGroups::{from_header, from_header_text, index_of,
  sample_of, index_for_record, sample_for_record}`, `ReadGroupInfo { id, sample, platform, library }`.
  `ReadGroups::samples` = distinct SM values in header order of first appearance.
* htsjdk conventions: `start`/`mate_start` = pos + 1 (0 when unset), tids -1 when unset, missing qualities (0xFF) ->
  empty `quals`, BI/BD string tags decoded phred+33.

## Deviations / not ported

* Requested but **non-existent in 4.6.1.0**: `ReadClipper.hardClipToRegionIncludingClippedBases`,
  `hardClipLeadingInsertions`, a `ClippingTail` overload of `getReadIndexForReferenceCoordinate`, and
  `getReadCoordinateForReferenceCoordinate` (4.6.1.0 only has the two `Pair<Integer, CigarOperator>` overloads, both
  ported). Checked by grep over the 4.6.1.0 source tree.
* `create_read_aligned_to_ref` does not store the `HC` attribute (no attribute map on `Read`); use
  `Haplotype::java_hash_code()` if a bamout needs it.
* ReadUtils methods needing the mate cigar (MC tag), OQ, headers, SAM writers, `getReadToMateMap` are not ported
  (`Read` has no such fields). `mate_is_unmapped` does not throw for unpaired reads (Java does); ported callers
  check `is_paired` first.
* `Haplotype::new` only `debug_assert`s the A/C/G/T/N alphabet (htsjdk throws). `Event::new` does not validate
  allele alphabets either. Symbolic / `*` / no-call alleles are not modelled beyond `would_be_symbolic_allele`.
* `Haplotype.isPartiallyDetermined` / PDHMM branch of `buildEventMapsForHaplotypes`: skipped (PDHMM out of scope).
  The `debug` logging argument is dropped.
* `hardClipAttributes` (flow-based tags) skipped. `clearAttributes` in `emptyRead` reduces to dropping BI/BD.
* `Reference`: GATK's quirk of not IUPAC-converting the very first byte when its cache window starts at position 0
  is not reproduced (all bases are normalised). Queries outside the contig panic.
* No HashMap/HashSet iteration order is involved anywhere in this crate.

## Testing

`cargo test -p m2-core` (10 test functions in 3 files, all passing):

* `tests/differential.rs` — 32,000 randomised cases generated by executing the real GATK classes
  (`tests/data/Gen.java`, run as `java -cp gatk-package-4.6.1.0-local.jar Gen.java out.tsv 400`; fixture
  `tests/data/java_differential.tsv`). Covers 46 fixture function groups: CigarBuilder (both modes), isGood, revertSoftClips,
  clipCigar, alignmentStartShift, convertTerminalInsertionToSoftClip, count* helpers, countClippedBases,
  computeAssociatedDistOnRead, trimCigarByReference/Bases, applyCigarToCigar, leftAlignIndels,
  getBasesCoveringRefInterval, readStartOnReferenceHaplotype, removeTrailingDeletions,
  appendClippedElementsFromCigarToCigar, calcAlignmentByteArrayOffset, isInsideDeletion,
  getReadIndexForReferenceCoordinate, soft start/end, adaptor boundary, hasWellDefinedFragmentSize, unclipped
  start/end, F1R2/F2R1, hardClipToRegion, softClipToRegionIncludingClippedBases, hard/softClipLowQualEnds,
  revertSoftClippedBases, hardClipAdaptorSequence, hardClipSoftClippedBases, hardClipByReferenceCoordinates
  Left/RightTail, hardClipBothEnds, softClipByReadCoordinates, getBasesAndBaseQualitiesAlignedOneToOne,
  countHighQualitySoftClips, getReadBase(Quality)AtReferenceCoordinate, isBaseInsideAdaptor, getMismatchCount,
  EventMap.fromHaplotype (+ MNP distances 0..3), getOverlappingEvents, Haplotype.trim, hashCode, insertAllele,
  Event minimal representation, makeCompoundEvents (via `EventMap.of`), HAPLOTYPE_EVENT_COMPARATOR,
  SIZE_AND_BASE_ORDER/equals, and createReadAlignedToRef (800 cases; the Java SW result is recorded in the fixture
  and replayed through the aligner closure). Inputs deliberately include malformed cigars, indels at read ends and
  next to clips, unmapped-flag reads, BI/BD tags; 1,760 cases are Java exceptions that Rust must match with a panic.
* `tests/java_cases.rs` — hand-picked cases with values printed by GATK (`tests/data/T.java`).
* `tests/io.rs` — `Reference` vs `CachingIndexedFastaSequenceFile` on a tiny FASTA with lower case/IUPAC
  (`tests/data/tiny.fasta`) and on the b37 chr20/21 FASTA; `read_from_record` + read groups vs htsjdk on 300 records
  of `/home/user/data/tumor_1.bam` (incl. unmapped, soft-clipped, indel reads) — fixtures from `tests/data/Gen2.java`.
  The two tests needing `/home/user/data` skip silently if the files are absent.

Not covered by a Java-derived test (straightforward ports, reviewed by eye only): `get_first_insertion_offset`,
`get_last_insertion_offset`, `get_first_aligned_base_offset`, `read_to_alignment_byte_array`,
`get_num_alignment_blocks`, `get_num_aligned_bases_counting_soft_clips`, `get_num_hard_clipped_bases`,
`unclipped_read_length`, `starts_or_ends_with_insertion_or_deletion`, the `Write*` clipping representations,
`soft_clip_both_ends_by_reference_coordinates` as a direct entry point (exercised only through
`soft_clip_to_region_including_clipped_bases`), `hard_clip_soft_clipped_bases_extra` with a non-zero extra,
`normalize_alleles` called directly (only through `left_align_indels`), `Haplotype::trim_ignore_ref_state(.., true)`,
the collapsed-haplotype `XC` attribute, BI/BD decoding from a real BAM (the test BAM has none), and symbolic alleles.

## Read tags without tag storage (p3/engine-b)

`types.rs` is frozen and `Read` has no tag storage. Two side channels, both off by default:

* `flow_tags`: with a flow-based likelihood engine the reader stores the `tp` bytes in `Read::base_ins_quals` and
  the phred values of `t0` (or `NO_T0` for an absent tag) in `Read::base_del_quals` instead of the BI / BD
  qualities, which no flow code path reads. They are clipped with the bases, as GATK clips these tags
  (`SAMRecordToGATKReadAdapter.hardClipAttributes`); the code that caps BI / BD of overlapping mates and the bamout
  check the switch.
* `read_tags`: a table (read name, flags) -> the records' `si`, `rq` (`--mutect3-dataset-mode ULTIMA`) and `NM`,
  `SA` presence (`--pileup-detection-bad-read-tolerance`), filled by the reader, read by position with a fallback
  to the read's first record (a clipped or realigned read has moved). The binary trims it 100 kb behind the
  regions that are done (`evict_before`), so it holds the reads in flight, not the file.

## Remote files (`src/remote.rs`, cargo feature `remote`, stage 8)

`gs://`, `s3://`, `http://`, `https://` (and `ftp://`) through htslib's libcurl back end. The feature turns on
the `curl`, `gcs` and `s3` features of `rust-htslib` (static libcurl and OpenSSL); the binary crate enables it by
default. Without it `is_remote` still recognises the paths and opening one fails with a message that says so.

* Read in place with range requests: alignment files (`m2-active::bam_input::open_indexed`), the reference
  (`m2-active::reference`: the `.fai` is fetched, a contig is one range request; a compressed FASTA goes through
  htslib's faidx), resources with a tabix or Tribble index (`m2-genotype::resources`).
* Copied to `$TMPDIR/mutect2-rs-remote-<pid>/` first (`localize`) and removed at exit: every other remote
  argument of every tool (`mutect2-rs/src/argv.rs` rewrites the argument list before the tools parse it; the
  `##...CommandLine` header keeps what was typed), and the index files of the above.
* htslib saves a remote index into the working directory and silently uses a file of that name that is already
  there. That is avoided by copying the index to the temporary directory and naming it with htslib's
  `url##idx##path` syntax.
* `RawFile`: the bytes of a file as stored, with seeking (`bgzf_open` + `bgzf_raw_read` + `hseek` on its hFILE;
  `hread` itself is an inline function that the bindings do not export).
* `init()` points `CURL_CA_BUNDLE` at the system certificate bundle when it is not set: the static libcurl has
  no default store and htslib only passes that variable on.
* Credentials are htslib's: `GCS_OAUTH_TOKEN`, the AWS variables and files. Public data needs none; a
  placeholder AWS key in the environment makes S3 reject the signed request (seen in the development sandbox).

Checked against GATK 4.6.1.0 on `gs://gatk-best-practices/somatic-b37` and `somatic-hg38` (GATK reaches them
anonymously): Mutect2 tumor-normal with reference, both BAMs, gnomAD and panel remote (hg38 tabix resources; b37
plain resources copied; b37 14 GB gnomAD and 728 MB WGS panel through their Tribble indexes), tumor-only with
`https://` BAM and resources (b37, hg38), a 3 Mb tumor-only run (344 records), `GetPileupSummaries` (b37 with
plain `-V`/`-L`, hg38 with `.vcf.gz`), `FilterMutectCalls -R gs://`: 10 runs, all identical. GATK fails when the
reference itself is an `https://` URL; the port reads it. `s3://1000genomes/...` (no GATK support): 773 records
equal to the run on the local copy of the same reads. `crates/mutect2-rs/tests/remote.rs` repeats the plumbing
without the network (a range-request HTTP server on the loopback interface).

Not done: remote outputs, requester-pays buckets (`GCS_REQUESTER_PAYS_PROJECT` is htslib's and untested),
`hdfs://`, a remote reference for a remote CRAM.

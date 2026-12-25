# m2-gdb: GenomicsDB workspaces

Reader and writer of the workspaces of GATK 4.6.1.0 `GenomicsDBImport` (GenomicsDB 1.5.4 over its TileDB fork),
in Rust. No native library is linked and no code is copied: the formats and the combine logic were re-implemented
from the GenomicsDB and TileDB sources (both MIT) and checked against workspaces written by GATK. The only
dependency is `flate2`, which the workspace already used; there is no cargo feature.

The native route was rejected: the `libtiledbgenomicsdb.so` inside GATK's genomicsdb jar needs `libjvm.so` and
exports JNI and C++-ABI symbols only.

## What is ported

- `GenomicsDBImport` (`crates/m2-tools/src/genomicsdb_import.rs`): a new workspace from single-sample VCFs
  (`-V` repeated, or `--sample-name-map`), one array per `-L` interval or per contig with
  `--merge-input-intervals`, one fragment per `--batch-size` samples. `--reader-threads`,
  `--max-num-intervals-to-import-in-parallel`, `--genomicsdb-shared-posixfs-optimizations`, `--consolidate`,
  the buffer sizes and `-R` are accepted without effect. GATK's checks kept: one sample per VCF, no MNPs,
  existing workspace refused unless `--overwrite-existing-genomicsdb-workspace`.
- `CreateSomaticPanelOfNormals -V gendb://DIR -R ref` (`crates/m2-tools/src/gendb.rs`, `query.rs` here).
- `SelectVariants -V gendb://DIR -R ref -O out.vcf`: the plain export only.
- `cargo run --release -p m2-tools --example gendb_dump DIR ref.fasta`: the VCF text GATK reads from a workspace.

## Verification (against GATK 4.6.1.0)

Workspaces of 3 to 8 samples from the DREAM normals/tumors and an HCC1143 tumor-only call set (b37 chr20),
written by GATK and by the port with the same arguments (`-V` and `--sample-name-map`, merged and separate
intervals, batches, arrays that start inside a deletion, an empty array):

- 5 workspace pairs: every cell and every attribute value equal after decompression (20 to 4,517 cells);
  `callset.json` and `vidmap.json` byte-identical; `vcfheader.vcf` equal but for the command-line line; array
  schemas equal but for the path they embed.
- GATK `CreateSomaticPanelOfNormals` from 3 port-written workspaces: identical to GATK's from its own.
- The port's `CreateSomaticPanelOfNormals` from 4 GATK-written workspaces (275 to 1,575 panel records) and from
  3 port-written ones: identical to GATK's.
- The port's `SelectVariants` export of 5 GATK-written workspaces (25 to 5,396 records): identical to GATK's.

The workspace is **not** byte-identical to GATK's: the zlib streams differ (other deflate implementation), the
fragment and metadata file names carry random ids and a timestamp, and `vcfheader.vcf` has this tool's command
line. What GATK reads from it is identical.

The fixture `crates/m2-tools/tests/data/gendb/` (test `genomicsdb_workspace_read_and_import_equal_gatk`) holds
a GATK-written workspace, GATK's panel and export from it, and the four input VCFs. The inputs are DREAM calls
with their positions moved into the first 300 kb (gaps capped at 60 bp, adjacency kept) so that the 300 kb
test reference serves; the expected files were made by GATK from those inputs.

## Format notes

- Workspace: `callset.json` (samples sorted by name, row = index), `vidmap.json` (ID, then the header's FORMAT
  and INFO lines in htsjdk's sorted order; contigs with cumulative offsets), `vcfheader.vcf`, one directory
  per array named `contig$start$end`.
- Array: `__array_schema.tdb`, `genomicsdb_meta_dir/` (column bounds, row range), fragments
  `__<uuid><thread>_<ms>/` with one gzip-compressed file per attribute (`_var` for variable-length values,
  whose offsets are delta-encoded), `__coords.tdb` (delta-encoded, stride 2) and `__book_keeping.tdb.gz`.
  1,000 cells per tile, cells in column-major order; column = contig offset + position - 1, row = sample.
- A record that spans several positions (INFO END, or a deletion) is stored twice: at its begin, and as an
  "END copy" at its last column whose END attribute holds the begin. When a later record of the sample begins
  inside it, the copy moves to the column before that record (and disappears if that is the begin). Of the
  records that begin at or before the first column of an array only the last one is kept, and only if it
  reaches the array.
- GATK queries an array over its own interval: a call stored before it is open at the first position (it
  appears as `*` there) but gets no record of its own.

## Not ported

- `GenomicsDBImport`: `--genomicsdb-update-workspace-path` (adding samples), `--merge-contigs-into-num-partitions`,
  `--header`, `--avoid-nio`, `--output-interval-list-to-file`, cloud paths, records with a FILTER value
  (refused; Mutect2's unfiltered calls have none), headers that declare one ID with different type or number
  in INFO and FORMAT, the float and histogram allele-specific raw annotations of HaplotypeCaller GVCFs
  (refused). GATK requires an index next to every VCF; the port reads the files sequentially and does not.
- Reading: workspaces of HaplotypeCaller GVCFs are not supported (fields with one value per genotype such as
  `PL` are refused when they have values; INFO combine operations other than the `DP` sum and the
  element-wise sum of `AS_SB_TABLE`-like fields are skipped with a warning), other compression than gzip,
  consolidated or updated arrays were not tested, cloud workspaces. An array is loaded into memory whole.
- `-L` / `-XL` with `gendb://` in `SelectVariants` (refused); in `CreateSomaticPanelOfNormals` `-L` filters
  the records of a full scan by overlap; GATK queries GenomicsDB by interval instead. One run with two
  intervals gave the same panel (109 records); more was not compared.
- `--call-genotypes` and the other `--genomicsdb-*` read options; `gendb://` in any other tool
  (`GenotypeGVCFs` is not part of this project).

# Changelog

## tximeta 1.33.1

- `summarizeToGene()` now works on the output of
  [`importData()`](https://thelovelab.github.io/tximeta/reference/importData.md) +
  [`updateMetadata()`](https://thelovelab.github.io/tximeta/reference/updateMetadata.md):
  with no `txomeInfo` in the metadata, the `gene_id` column of `rowData`
  is used as `tx2gene` (transcripts with `NA` gene are not used). If the
  object has `rowRanges`, gene ranges are derived from the transcript
  ranges (`assignRanges="range"` or `"abundant"`); genes with
  transcripts on more than one chromosome or strand are dropped with a
  warning.
- [`updateMetadata()`](https://thelovelab.github.io/tximeta/reference/updateMetadata.md)
  now returns `gene_id` (and other single-valued list columns from
  TxDb-based matches) as a character vector rather than a
  `CharacterList`. Previously
  `data.frame(tx=..., gene=mcols(se)$gene_id)` silently expanded the
  list column, giving a wrong `tx2gene`. Output of
  [`tximeta()`](https://thelovelab.github.io/tximeta/reference/tximeta.md)
  is unchanged (`gene_id` in `rowRanges` remains a `CharacterList`).
- Fix bug in
  [`updateMetadata()`](https://thelovelab.github.io/tximeta/reference/updateMetadata.md)
  where the function failed with `object 'rowdata' not found` if the
  first index in `order` had no matching transcripts (e.g. an
  unrecognized annotated digest), even when `txpData` was provided.
  Unrecognized indices now print a single message.
- Fix bug in
  [`updateMetadata()`](https://thelovelab.github.io/tximeta/reference/updateMetadata.md)
  where a `txpData` (or registry data) with a single metadata column was
  silently dropped.
- The error message when `metadata(se)$txomeInfo` is missing no longer
  says
  [`importData()`](https://thelovelab.github.io/tximeta/reference/importData.md)
  is unsupported, and explains how to summarize
  [`updateMetadata()`](https://thelovelab.github.io/tximeta/reference/updateMetadata.md)
  output to gene level with `tx2gene`.

## tximeta 1.32.0

- [`importData()`](https://thelovelab.github.io/tximeta/reference/importData.md)
  now supports `type="salmon"` for mixed reference transcript workflows,
  where *salmon* quantifies against an index that combines annotated
  (e.g. GENCODE, Ensembl) and novel (e.g. *de novo* assembled)
  transcripts. Because *salmon* does not record per-sub-index digests
  itself, a companion Snakemake rule
  ([thelovelab/salmon-with-mixed-ref](https://github.com/thelovelab/salmon-with-mixed-ref))
  computes them at index time, and the new `mixedDigest` argument points
  [`importData()`](https://thelovelab.github.io/tximeta/reference/importData.md)
  to the resulting JSON file. This brings *salmon* users the same
  provenance tracking previously available only for *oarfish*: the
  annotated portion of a combined index is still recognized, so
  [`inspectDigests()`](https://thelovelab.github.io/tximeta/reference/inspectDigests.md)
  and
  [`updateMetadata()`](https://thelovelab.github.io/tximeta/reference/updateMetadata.md)
  can attach transcript and gene metadata automatically. See the “How it
  works” section of the README and the “Mixed reference transcripts”
  section (subsection “salmon mixed reference”) of the vignette.
- New argument `gencode_gtf_prefix` in
  [`tximeta()`](https://thelovelab.github.io/tximeta/reference/tximeta.md)
  to specify a non-default GENCODE GTF, e.g. `"primary_assembly"` or
  `"basic"`.
- Support for GENCODE 50 (H.s.), M39 (M.m.), and Ensembl 116.
- Bug fixes in
  [`updateMetadata()`](https://thelovelab.github.io/tximeta/reference/updateMetadata.md)
  (`prefer` argument now respected, missing character columns filled
  with `NA`) and in `checkViaAHub()`.
- Tests and vignette updated for the reduced tximportData (\>= 1.41.1).
- Added contributing guidelines (CONTRIBUTING.md) and updated diagrams.

## tximeta 1.31.9

- Fix bug where
  [`updateMetadata()`](https://thelovelab.github.io/tximeta/reference/updateMetadata.md)
  ignored its `prefer` argument, always using the default order of
  registries.
- Fix bug in
  [`updateMetadata()`](https://thelovelab.github.io/tximeta/reference/updateMetadata.md)
  where character columns added to `rowData` were filled with the string
  `"NA"` instead of `NA` for transcripts without metadata.
- Tests and vignette updated for the reduced tximportData (\>= 1.41.1),
  which no longer contains the GENCODE v48 GTF.

## tximeta 1.31.6

- Fix bug in internal function checkViaAHub()

## tximeta 1.31.4

- GENCODE 50 (H.s.), M39 (M.m), and Ensembl 116 (June 2026). (except for
  Drosophila which has a GTF issue)

## tximeta 1.31.3

- [`importData()`](https://thelovelab.github.io/tximeta/reference/importData.md)
  now supports `type="salmon"` for mixed reference transcript workflows.
  A new `mixedDigest` argument accepts the filename (relative to each
  sample’s quantification directory) of a JSON file containing
  per-sub-index sha256 digests, produced by a companion Snakemake rule
  using `compute_fasta_digest`. The digest structure is compatible with
  the existing
  [`inspectDigests()`](https://thelovelab.github.io/tximeta/reference/inspectDigests.md)
  and
  [`updateMetadata()`](https://thelovelab.github.io/tximeta/reference/updateMetadata.md)
  functions.

## tximeta 1.31.2

- New argument `gencode_gtf_prefix` in
  [`tximeta()`](https://thelovelab.github.io/tximeta/reference/tximeta.md)
  allows users to specify a non-default GTF file for GENCODE
  transcriptomes. The prefix refers to the string between `gencode.vXX.`
  and `.annotation.gtf.gz` in the GENCODE FTP filename,
  e.g. `"primary_assembly"`, `"basic"`, or `"chr_patch_hapl_scaff"`
  (comprehensive annotation on all regions).

## tximeta 1.30.0

- Updates to vignette to mention edgeR’s new function
  `DGEListFromTximeta`.
- Fix the ‘call dbDisconnect() when finished’ message by explicitly
  doing it on exit. Thanks to Gordon Smyth for noting this.

## tximeta 1.29.4

- Fixing sapply bug in inspectDigests and updateMetadata.

## tximeta 1.29.3

- Fixing github actions workflow re quarto issue.

## tximeta 1.28.0

- Addition of
  [`makeLinkedTxpData()`](https://thelovelab.github.io/tximeta/reference/linkedTxpData.md)
  a lightweight version of
  [`makeLinkedTxome()`](https://thelovelab.github.io/tximeta/reference/linkedTxome.md).
- [`makeLinkedTxome()`](https://thelovelab.github.io/tximeta/reference/linkedTxome.md)
  will now accept a `digest` and `indexName`, as an alternative to
  pointing to a `indexDir`.
- `makeLinkedTxome/TxpData` both now prompt if a `digest` matches one in
  the pre-computed digest table.
- Addition of three new functions.
  [`importData()`](https://thelovelab.github.io/tximeta/reference/importData.md),
  [`inspectDigests()`](https://thelovelab.github.io/tximeta/reference/inspectDigests.md),
  [`updateMetadata()`](https://thelovelab.github.io/tximeta/reference/updateMetadata.md)
  allowing import of *oarfish* (v0.9.0) quantification files when
  `annotated` and `novel` reference transcript sets have been mixed.
- TODO: As of *tximeta* v1.28.0, some more work is needed to resolve how
  the `add*()` and `retrieve*()` functions will work, as well as
  `summarizeToGene()` for data imported with
  [`importData()`](https://thelovelab.github.io/tximeta/reference/importData.md).

## tximeta 1.27.11

- Addition of
  [`makeLinkedTxpData()`](https://thelovelab.github.io/tximeta/reference/linkedTxpData.md)
  a lightweight version of
  [`makeLinkedTxome()`](https://thelovelab.github.io/tximeta/reference/linkedTxome.md).

## tximeta 1.27.6

- [`makeLinkedTxome()`](https://thelovelab.github.io/tximeta/reference/linkedTxome.md)
  will now accept a `digest` and `indexName`, as an alternative to
  pointing to a `indexDir`.

## tximeta 1.27.4

- Addition of three new functions.
  [`importData()`](https://thelovelab.github.io/tximeta/reference/importData.md),
  [`inspectDigests()`](https://thelovelab.github.io/tximeta/reference/inspectDigests.md),
  [`updateMetadata()`](https://thelovelab.github.io/tximeta/reference/updateMetadata.md)
  allowing import of *oarfish* (v0.9.0) quantification files when
  `annotated` and `novel` reference transcript sets have been mixed.
  TODO: As of *tximeta* v1.28.0, some more work to do is the development
  of linkedTxpData and resolving how the `add*()` and `retrieve*()`
  functions will work, as well as `summarizeToGene()`.
- Major code reorganiziation, splitting out alevin-processing code and
  moving a number of metadata sub-routines to `metadata_helpers.R`.

## tximeta 1.27.2

- GENCODE 49 (H.s.), M38 (M.m), and Ensembl 115 (Sep 2025)

## tximeta 1.27.1

- GENCODE 48 (H.s.), M37 (M.m), and Ensembl 114 (May 2025)

## tximeta 1.25.1

- Added `skipRanges` to `summarizeToGene` which allows summarization of
  assay data when `skipMeta` was used and therefore ranges should not be
  used / output in summarization.

## tximeta 1.23.5

- GENCODE 47 (H.s.), M36 (M.m), and Ensembl 113 (Oct 2024)

## tximeta 1.23.1

- GENCODE 46 (H.s.), M35 (M.m), and Ensembl 112 (May 2024)

## tximeta 1.21.4

- Changing language in docs to “digest” instead of “checksum”.

## tximeta 1.21.3

- GENCODE 44 (H.s.), M34 (M.m), and Ensembl 111 (Jan 2024)
- RefSeq p13 for human, p6 for mouse

## tximeta 1.20.0

- Add argument to summarizeToGene(): `assignRanges` that takes either
  “range” (default) or “abundant”, and determines the ranges that are
  attached to the SE (rowRanges). Note that this new argument does not
  affect the data aggregation at all (counts and abundance are
  summarized to gene by `tximport`). The default behavior of
  summarizeToGene() returns ranges that correspond to the `range` of the
  isoforms of the gene, that is the leftmost basepair to the rightmost
  basepair of any isoform. The non-default “abundant” instead returns
  the range of the most abundant isoform in the data, averaging over
  samples. Information about the choice of range is included in `mcols`
- Added support for piscem-infer: `type="piscem"` also auto-detected
  from file ending.

## tximeta 1.19.8

- Added support for piscem-infer: `type="piscem"` also auto-detected
  from file ending.

## tximeta 1.19.6

- Fixed genome build for mouse M26 and higher to GRCm39, thanks to
  Charlotte Soneson.

## tximeta 1.14.0

- Allow GTF specification in linkedTxome to be a serialized GRanges file
  (a file path to a .rda or .RData file). This bypasses some apparent
  issue where makeTxDbFromGFF fails while makeTxDbFromGRanges works.
- Up to GENCODE 40 (H.s.), M29 (M.m), and Ensembl 106

## tximeta 1.10.0

- Added more tximeta() messaging about specifying the ‘source’ in
  linkedTxome. Essentially, this triggers GTF processing behavior that
  users may want to avoid, and so specifying a string other than
  “Ensembl” may be preferred. Also added note to vignette.
- Added note to vignette about alevin import with tximeta where the
  ‘tgMap’ step requires gene IDs and not gene symbols.
- Added hashes for: GENCODE 38 (H.s.), M27 (M.m), and Ensembl 104;
  GENCODE 37 (H.s.), M26 (M.m), and Ensembl 103; GENCODE 36 and Ensembl
  102.
- Fixed a bug around AnnotationHub pulldown when using RefSeq as the
  source.
- Fixed a bug where multiple parsed Ensembl GTF TxDb would be added to
  the BiocFileCache with the same rname.

## tximeta 1.8.0

- Added ‘fromDb’ argument to addIds() to allow IDs to be added from the
  associated TxDb/EnsDb instead of the org package (which is used by
  default). Feature suggestion from Kristoffer Vitting-Seerup.
- Added function retrieveCDNA() that will download or load a cached
  version of the transcript sequences used for quantification. Note that
  the returned sequences are not ordered or matched to the rows of the
  SummarizedExperiment object. Feature suggestion from Kristoffer
  Vitting-Seerup.
- Added function addCDS() that will add CDS ranges for coding
  transcripts (and fills in original ranges for non-coding), as well as
  a ‘coding’ column as a logical indicator. Feature suggestion from
  Kristoffer Vitting-Seerup.
- Added option that environmental variable TXIMETA_HUB_CACHE can be used
  to set tximeta’s cache location, to avoid prompting the user on the
  first run of tximeta().
- tximeta() will now pull GENCODE TxDb from AnnotationHub when it is
  listed there (only Homo sapiens are at this point in time). Thanks to
  Leonardo Collado-Torres for the suggestion!
- Now summarizeToGene() will add a column tx_ids, which is a
  CharacterList of the transcript IDs.

## tximeta 1.6.0

- Added PLOS Computational Biology citation! :-)
- Added function `splitSE` to split one assay of a SummarizedExperiment
  into multiple assays, each containing features of a given type.
- Added a wrapper function makeDGEList() to simplify making a DGEList
  for use with edgeR. See vignette for example.
- tximeta will now make use of EnsDb created and distributed on
  AnnotationHub, unless useHub=FALSE. Also, a new function retrieveDb()
  can be called on a SummarizedExperiment to retrieve the underlying
  TxDb or EnsDb.
- tximeta can now use `customMetaInfo` argument to locate a custom
  metadata information file such as `meta_info.json`, which should
  contain a tage, `index_seq_hash`, with the SHA-256 hash value of the
  reference transcripts.
- Added `markDuplicateTxps` argument to add `hasDuplicate` and
  `duplicates` columns to rowData of SummarizedExperiment. One note is
  that, for efficiency, this argument and `cleanDuplicateTxps` will now
  share a duplicates CharacterList that is stored in the BiocFileCache,
  with the name `dups-...`. Therefore, if you have previously used
  `cleanDuplicateTxps`, you may need to bfcremove() any `dups-...`
  entries. Summarization to gene level will keep track of `numDupSets`
  per gene which informs about the number of transcripts sets
  (equivalence classes by transcript sequence content).
- If during the indexing step, user didn’t use –gencode for a Gencode
  transcriptome file, tximeta will deal with this internally now by
  stripping all characters after the vertical bar `|`, in order to match
  long transcript names in the `quant.sf` files to the correct
  transcript names in the GTF.

## tximeta 1.4.0

- tximeta will now pull down RefSeq seqinfo, using the dirname() of the
  GTF location, and assuming some consistency in the structure of the
  assembly_report.txt that is located in the same directory. Needs more
  testing though across releases and organisms.
- expanded caching of ranges to exons and genes as well. Exons in
  particular take a long time to build from TxDb, so this saves quite a
  lot of time.
- new ‘addExons’ function will add exons to trancript-level summarized
  experiments, by replacing transcript GRanges with exon-by-transcript
  GRangesList. Purposely designed only for transcript-level, see note in
  ?addExons
- tximeta now also caches the transcript ranges themselves, rather than
  just the TxDb. This shaves extra seconds off the tximeta() call!
- add ‘skipSeqinfo’ argument, which avoids attempting to fetch
  chromosome information (from UCSC) if set to TRUE.

## tximeta 1.2.0

- Specifying gene=TRUE in addIds() when rows are transcripts will
  attempt to use a gene_id column to map the IDs. This usually gives a
  better mapping rate.
- Cut off version number from Ensembl names only (not GENCODE)
- Added ‘cleanDuplicateTxps’ argument, which does a lot of work for the
  user: it downloads the FASTA from the source, identifies duplicate
  transcripts (identical cDNA sequence) then looks to see if transcripts
  that are in the quantification files, but missing from the GTF, could
  be renamed from the list of duplicate transcripts such that they would
  be present in the GTF.
- Added coding \* non-coding combinations of Ensembl transcriptomes to
  the hash table. Must be in this order: coding, then non-coding.
- Added support for dammit de novo transcriptomes.
- Added summarizeToGene as a method, to avoid conflicts with tximport.
- Added in Charlotte’s code to split out GENCODE and Ensembl code for
  generating transcript ranges.
